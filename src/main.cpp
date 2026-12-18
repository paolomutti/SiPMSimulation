#include <array>
#include <chrono>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <thread>

#include "config.h"
#include "fers.h"
#include "material.h"
#include "nn.h"
#include "optics.h"
#include "output.h"
#include "rng.h"
#include "selftest.h"
#include "simulation.h"
#include "sipm.h"

int main(int argc, char** argv) {
  Config cfg;
  try {
    cfg = parse_args(argc, argv);
  } catch (const std::exception& ex) {
    std::cerr << "error: " << ex.what() << "\n\n";
    print_usage(std::cerr);
    return 1;
  }
  if (cfg.run.help) {
    print_usage(std::cout);
    return 0;
  }

  Gs20Material mat(cfg.mat);
  FersA5202 fers(cfg);
  if (cfg.run.selftest) return run_selftest(cfg, mat, fers);

  if (cfg.nn.fit_hidden > 0) {
    bool ok = NnReco::train_mlp(cfg.nn.data, cfg.nn.weights, cfg.nn.fit_hidden,
                                cfg.nn.fit_epochs, cfg.run.seed, cfg.geom.size_z_mm,
                                cfg.nn.arch == "cnn");
    return ok ? 0 : 1;
  }

  print_config(std::cout, cfg);
  std::cout << "N_Li6 = " << mat.li6_density_cm3() << " cm-3, Sigma = "
            << mat.macro_sigma_cm(cfg.neu.energy_eV) << " cm-1, lambda = "
            << mat.mean_free_path_mm(cfg.neu.energy_eV) << " mm, P_capture(4 mm) = "
            << mat.capture_probability(cfg.geom.size_z_mm, cfg.neu.energy_eV) << "\n";
  std::cout << "readout: " << fers.charge_per_phe_pC() << " pC/phe, preamp "
            << fers.preamp_gain_V_per_pC() << " V/pC, " << fers.adc_per_phe()
            << " ADC/phe (max " << fers.adc_max() << "), threshold "
            << cfg.fers.threshold_adc << " ADC, ToT max " << fers.tot_max_counts()
            << " LSB\n\n";

  Rng rng(cfg.run.seed);
  SipmArray sipm(cfg);
  std::cout << "channel map: Hamamatsu panel map applied, physical pixel 0 -> A5202 channel "
            << sipm.channel_of(0) << ", pixel 63 -> channel " << sipm.channel_of(63) << "\n";

  OpticsMap map;
  if (cfg.src.mode == "led") {
    std::cout << "LED mode: pulsed LED, mu = " << cfg.src.led_mean_photons
              << " photons/pulse on A5202 channel " << cfg.src.led_pixel << " (physical pixel "
              << sipm.pixel_of_channel(cfg.src.led_pixel) << ", no scintillator/optics)\n\n";
  } else {
    if (!cfg.opt.map_in.empty()) {
      if (!map.load(cfg.opt.map_in)) {
        std::cerr << "error: cannot load optics map from " << cfg.opt.map_in << "\n";
        return 1;
      }
      std::cout << "optics map loaded from " << cfg.opt.map_in << "\n";
    } else {
      std::cout << "building optical collection map (" << cfg.opt.grid_x << "x" << cfg.opt.grid_y
                << "x" << cfg.opt.grid_z << " cells, " << cfg.opt.photons_per_cell
                << " photons/cell) ...\n";
      map.build(cfg, [&](double x, double y) { return sipm.pixel_of(x, y); }, rng);
      if (!cfg.opt.map_out.empty() && !map.save(cfg.opt.map_out)) {
        std::cerr << "error: cannot write optics map to " << cfg.opt.map_out << "\n";
        return 1;
      }
      if (!cfg.opt.map_out.empty())
        std::cout << "optics map saved to " << cfg.opt.map_out << "\n";
    }
    std::cout << "mean collection efficiency = " << map.mean_ce() << "\n\n";
  }

  if (cfg.live.enabled) cfg.run.events = cfg.live.events;
  std::cout << "simulating " << cfg.run.events << " neutrons ...\n";
  Simulation sim(cfg, rng, mat, sipm, map, fers);
  SimResults res;
  if (cfg.live.enabled) {
    output::ensure_dirs(cfg.live.outdir);
    double dt = 1.0 / cfg.live.hz;
    std::cout << "live mode: " << cfg.live.events << " neutrons at " << cfg.live.hz
              << " Hz, frames in " << cfg.live.outdir
              << "/ (watch with: gnuplot scripts/plot_live.gp)\n";
    std::array<long, 65> zero_pix{};
    std::array<long, 64> zero_adc{};
    output::write_live_frame(cfg.live.outdir, cfg, -1, 0.0, 0.0, zero_pix, zero_adc);
    res = sim.run([&](long e, double x, double y, const std::array<long, 65>& n_pix,
                      const std::array<long, 64>& adc_pix) {
      output::write_live_frame(cfg.live.outdir, cfg, e, x, y, n_pix, adc_pix);
      std::cout << "event " << e << "  true interaction (" << x << ", " << y << ") mm"
                << std::endl;
      std::this_thread::sleep_for(std::chrono::duration<double>(dt));
    });
  } else {
    res = sim.run();
  }

  output::ensure_dirs(cfg.run.outdir);
  output::write_run_info(cfg.run.outdir, cfg, mat, map, fers, res);
  output::write_events(cfg.run.outdir, res);
  output::write_depth_hist(cfg.run.outdir, res);
  output::write_depth_model(cfg.run.outdir, cfg, mat, res);
  output::write_total_phe_hist(cfg.run.outdir, res);
  output::write_total_adc_hist(cfg.run.outdir, res);
  output::write_pixel_mean(cfg.run.outdir, res);
  output::write_pixel_adc_mean(cfg.run.outdir, res);
  output::write_pixel_maps_phys(cfg.run.outdir, cfg, res);
  output::write_pixel_hist(cfg.run.outdir, res);
  output::write_pixel_adc_hist(cfg.run.outdir, res);
  output::write_pixel_tot_hist(cfg.run.outdir, res);
  output::write_ce_profiles(cfg.run.outdir, map);
  output::write_gamma_hist(cfg.run.outdir, res);
  output::write_reco_events(cfg.run.outdir, res);
  output::write_reco_diff(cfg.run.outdir, cfg, res);
  if (cfg.nn.train) output::write_nn_train(cfg.run.outdir, cfg, res);

  long tot_counts = 0;
  double tot_sum = 0.0, adc_sum = 0.0;
  for (size_t i = 0; i < res.total_phe_hist.size(); ++i) {
    tot_counts += res.total_phe_hist[i];
    tot_sum += static_cast<double>(i) * res.total_phe_hist[i];
  }
  for (size_t i = 0; i < res.total_adc_hist.size(); ++i) {
    adc_sum += static_cast<double>(i) * res.total_adc_hist[i];
  }
  if (res.gamma_n > 0)
    std::cout << "gammas: " << res.gamma_n << " total, direct SiPM " << res.gamma_direct
              << ", in GS20 " << res.gamma_gs20 << ", escaped " << res.gamma_escaped << "\n";
  std::cout << "\ncaptured " << res.n_captured << " / " << res.n_events
            << " neutrons (transmitted " << res.n_transmitted
            << ", absorbed by collimator " << res.n_absorbed << ")\n";
  std::cout << "mean total phe per capture = "
            << (tot_counts > 0 ? tot_sum / tot_counts : 0.0) << "\n";
  std::cout << "mean total ADC per capture = "
            << (tot_counts > 0 ? adc_sum / tot_counts : 0.0) << "\n";
  if (!res.reco.empty()) {
    double s2p = 0.0, s2t = 0.0, s2m = 0.0, s2n = 0.0;
    long np = 0, nt = 0, nm = 0, nn = 0;
    for (const RecoEvent& re : res.reco) {
      if (std::isfinite(re.pha_x)) {
        double dx = re.pha_x - re.true_x, dy = re.pha_y - re.true_y;
        s2p += dx * dx + dy * dy;
        ++np;
      }
      if (std::isfinite(re.tot_x)) {
        double dx = re.tot_x - re.true_x, dy = re.tot_y - re.true_y;
        s2t += dx * dx + dy * dy;
        ++nt;
      }
      if (std::isfinite(re.ml_x)) {
        double dx = re.ml_x - re.true_x, dy = re.ml_y - re.true_y;
        s2m += dx * dx + dy * dy;
        ++nm;
      }
      if (std::isfinite(re.nn_x)) {
        double dx = re.nn_x - re.true_x, dy = re.nn_y - re.true_y;
        s2n += dx * dx + dy * dy;
        ++nn;
      }
    }
    std::cout << "reco CoG RMS (PHA amplitude weights): "
              << (np > 0 ? std::sqrt(s2p / np) : 0.0) << " mm  (" << np << " events)\n";
    std::cout << "reco CoG RMS (ToT weights): "
              << (nt > 0 ? std::sqrt(s2t / nt) : 0.0) << " mm  (" << nt << " events)\n";
    std::cout << "reco ML RMS (optics-map likelihood fit): "
              << (nm > 0 ? std::sqrt(s2m / nm) : 0.0) << " mm  (" << nm << " events)\n";
    std::cout << "reco NN RMS (MLP inference): "
              << (nn > 0 ? std::sqrt(s2n / nn) : 0.0) << " mm  (" << nn << " events)\n";
  }
  std::cout << "output written to " << cfg.run.outdir << "/ (plot with: gnuplot scripts/plot_all.gp)\n";
  return 0;
}

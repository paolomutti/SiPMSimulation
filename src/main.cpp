#include <iostream>
#include <stdexcept>

#include "config.h"
#include "fers.h"
#include "material.h"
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

  OpticsMap map;
  if (cfg.src.mode == "led") {
    std::cout << "LED mode: pulsed LED, mu = " << cfg.src.led_mean_photons
              << " photons/pulse on pixel " << cfg.src.led_pixel << " (no scintillator/optics)\n\n";
  } else {
    std::cout << "building optical collection map (" << cfg.opt.grid_x << "x" << cfg.opt.grid_y
              << "x" << cfg.opt.grid_z << " cells, " << cfg.opt.photons_per_cell
              << " photons/cell) ...\n";
    map.build(cfg, [&](double x, double y) { return sipm.pixel_of(x, y); }, rng);
    std::cout << "mean collection efficiency = " << map.mean_ce() << "\n\n";
  }

  std::cout << "simulating " << cfg.run.events << " neutrons ...\n";
  Simulation sim(cfg, rng, mat, sipm, map, fers);
  SimResults res = sim.run();

  output::ensure_dirs(cfg.run.outdir);
  output::write_run_info(cfg.run.outdir, cfg, mat, map, fers, res);
  output::write_events(cfg.run.outdir, res);
  output::write_depth_hist(cfg.run.outdir, res);
  output::write_depth_model(cfg.run.outdir, cfg, mat, res);
  output::write_total_phe_hist(cfg.run.outdir, res);
  output::write_total_adc_hist(cfg.run.outdir, res);
  output::write_pixel_mean(cfg.run.outdir, res);
  output::write_pixel_adc_mean(cfg.run.outdir, res);
  output::write_pixel_hist(cfg.run.outdir, res);
  output::write_pixel_adc_hist(cfg.run.outdir, res);
  output::write_pixel_tot_hist(cfg.run.outdir, res);
  output::write_ce_profiles(cfg.run.outdir, map);

  long tot_counts = 0;
  double tot_sum = 0.0, adc_sum = 0.0;
  for (size_t i = 0; i < res.total_phe_hist.size(); ++i) {
    tot_counts += res.total_phe_hist[i];
    tot_sum += static_cast<double>(i) * res.total_phe_hist[i];
  }
  for (size_t i = 0; i < res.total_adc_hist.size(); ++i) {
    adc_sum += static_cast<double>(i) * res.total_adc_hist[i];
  }
  std::cout << "\ncaptured " << res.n_captured << " / " << res.n_events
            << " neutrons (transmitted " << res.n_transmitted << ")\n";
  std::cout << "mean total phe per capture = "
            << (tot_counts > 0 ? tot_sum / tot_counts : 0.0) << "\n";
  std::cout << "mean total ADC per capture = "
            << (tot_counts > 0 ? adc_sum / tot_counts : 0.0) << "\n";
  std::cout << "output written to " << cfg.run.outdir << "/ (plot with: gnuplot scripts/plot_all.gp)\n";
  return 0;
}

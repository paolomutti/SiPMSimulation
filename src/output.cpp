#include "output.h"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <stdexcept>

#include "fers.h"

namespace output {

namespace {
std::ofstream open_file(const std::string& dir, const std::string& name) {
  std::ofstream f(dir + "/" + name);
  if (!f) throw std::runtime_error("cannot open " + dir + "/" + name);
  f << std::setprecision(10);
  return f;
}

double hist_mean(const std::vector<long>& h) {
  long counts = 0;
  double sum = 0.0;
  for (size_t i = 0; i < h.size(); ++i) {
    counts += h[i];
    sum += static_cast<double>(i) * h[i];
  }
  return counts > 0 ? sum / counts : 0.0;
}
}  // namespace

void ensure_dirs(const std::string& dir) {
  std::filesystem::create_directories(dir);
  std::filesystem::create_directories(dir + "/plots");
}

void write_run_info(const std::string& dir, const Config& cfg, const Gs20Material& mat,
                    const OpticsMap& map, const FersA5202& fers, const SimResults& res) {
  std::ofstream f = open_file(dir, "run_info.txt");
  double E = cfg.neu.energy_eV;
  double sigma_b = mat.sigma_li6_b(E);
  double sigma_cm2 = mat.sigma_li6_cm2(E);
  double sigma_macro = mat.macro_sigma_cm(E);
  double lambda_mm = mat.mean_free_path_mm(E);
  double p_cap = mat.capture_probability(cfg.geom.size_z_mm, E);
  double p_cap_natural = 1.0 - std::exp(-cfg.mat.li_total_cm3 * cfg.mat.li6_natural_abundance *
                                             sigma_cm2 * cfg.geom.size_z_mm / 10.0);

  double mean_phe = hist_mean(res.total_phe_hist);
  double mean_adc = hist_mean(res.total_adc_hist);
  double tot_sum = 0.0;
  for (const auto& h : res.pixel_tot_sum) tot_sum += h;
  double mean_tot_lsb = (res.n_captured > 0) ? tot_sum / (64.0 * res.n_captured) : 0.0;

  f << "# run_info: thermal neutron detector simulation\n";
  f << "# units: phe up to the SiPM, ADC counts and ToT in LSB after the FERS A5202\n\n";
  f << "[config]\n";
  f << "geometry_mm = " << cfg.geom.size_x_mm << " " << cfg.geom.size_y_mm << " "
    << cfg.geom.size_z_mm << " (SiPM coupled on z=" << cfg.geom.size_z_mm << " face)\n";
  f << "scintillator = GS20 Li-glass, rho = " << cfg.mat.density_g_cm3 << " g/cm3\n";
  f << "N_Li_total_cm3 = " << cfg.mat.li_total_cm3 << "\n";
  f << "N_Li6_cm3 = " << mat.li6_density_cm3() << " (enrichment " << cfg.mat.li6_enrichment
    << ", natural abundance " << cfg.mat.li6_natural_abundance << ")\n";
  f << "Li_mass_fraction = " << mat.li_mass_fraction() << "\n";
  f << "neutron_energy_eV = " << E << "\n";
  f << "sigma_Li6(E) = " << sigma_b << " b (940 b at 0.0253 eV, 1/v scaling)\n";
  f << "Sigma_macro = " << sigma_macro << " cm-1\n";
  f << "mean_free_path_mm = " << lambda_mm << "\n";
  f << "capture_probability_4mm = " << p_cap << " (natural Li: " << p_cap_natural << ")\n";
  f << "Q_value_MeV = " << cfg.reaction.q_value_MeV << "\n";
  f << "light_yield_ph_per_MeV = " << cfg.light.yield_ph_per_MeV << "\n";
  f << "quench_factor = " << cfg.light.quench_factor << "\n";
  f << "photons_per_capture = " << cfg.light.yield_ph_per_MeV * cfg.light.quench_factor *
                                       cfg.reaction.q_value_MeV << "\n";
  f << "reflectivity_5_faces = " << cfg.opt.reflectivity
    << (cfg.opt.reflector_diffuse ? " (diffuse)" : " (specular)") << "\n";
  f << "n_glass/n_grease/n_sipm = " << cfg.mat.n_glass << "/" << cfg.opt.n_grease << "/"
    << cfg.opt.n_sipm << "\n";
  f << "attenuation_length_mm = " << cfg.mat.attenuation_length_mm << "\n";
  f << "sipm = S14161-3050AS-08 8x8, pitch " << cfg.sipm.pitch_mm << " mm, active "
    << cfg.sipm.active_mm << " mm, PDE " << cfg.sipm.pde << " at 395 nm\n";
  f << "sipm_bias: VBR = " << cfg.sipm.vbr_V << " V, Vop = VBR + " << cfg.sipm.overvoltage_V
    << " V, gain = " << cfg.sipm.gain << " e/phe\n";
  f << "fers = A5202 (2x CITIROC-1A), range " << (cfg.fers.hg ? "HG" : "LG")
    << ", Cf = " << cfg.fers.cf_fF << " fF, shaper_gain = " << cfg.fers.shaper_gain << "\n";
  f << "fers_adc = " << cfg.fers.adc_bits << " bit over " << cfg.fers.adc_fs_V
    << " V full scale, noise = " << cfg.fers.noise_lsb << " LSB\n";
  f << "source = " << cfg.src.mode
    << (cfg.src.mode == "led" ? " (LED mu=" + std::to_string(cfg.src.led_mean_photons) +
        " ph/pulse, pixel " + std::to_string(cfg.src.led_pixel) + ")" : " (thermal neutron beam)")
    << "\n";
  f << "fers_timing = threshold " << cfg.fers.threshold_adc << " ADC (ZS "
    << (cfg.fers.zero_suppress ? "on" : "off") << "), fast shaper "
    << cfg.fers.fast_shaper_ns << " ns, ToT LSB = " << cfg.fers.tot_lsb_ns
    << " ns, " << cfg.fers.tot_bits << " bit (max " << ((1 << cfg.fers.tot_bits) - 1)
    << " LSB); ToT is stored in LSB, not in time\n\n";
  f << "[readout chain]\n";
  f << "charge_per_phe_pC = " << fers.charge_per_phe_pC() << "\n";
  f << "preamp_gain_V_per_pC = " << fers.preamp_gain_V_per_pC() << "\n";
  f << "adc_max = " << fers.adc_max() << "\n";
  f << "adc_per_phe = " << fers.adc_per_phe() << "\n";
  f << "tot_max_lsb = " << fers.tot_max_counts() << "\n";
  f << "preamp_linear_range = 160 fC .. 400 pC (CITIROC-1A spec)\n\n";
  f << "[results]\n";
  f << "n_events = " << res.n_events << "\n";
  f << "n_captured = " << res.n_captured << "\n";
  f << "n_transmitted = " << res.n_transmitted << "\n";
  f << "measured_capture_fraction = "
    << (res.n_events > 0 ? static_cast<double>(res.n_captured) / res.n_events : 0.0) << "\n";
  f << "mean_collection_efficiency = " << map.mean_ce() << "\n";
  f << "expected_mean_total_phe = " << cfg.light.yield_ph_per_MeV * cfg.light.quench_factor *
                                           cfg.reaction.q_value_MeV * map.mean_ce() * cfg.sipm.pde
                                    << "\n";
  f << "measured_mean_total_phe = " << mean_phe << "\n";
  f << "expected_mean_total_adc = " << mean_phe * fers.adc_per_phe() << "\n";
  f << "measured_mean_total_adc = " << mean_adc << "\n";
  f << "measured_mean_tot_per_channel_LSB = " << mean_tot_lsb << "\n";
}

void write_events(const std::string& dir, const SimResults& res) {
  std::ofstream f = open_file(dir, "events.dat");
  f << "# event x_mm y_mm z_mm n_photons n_reach_sipm total_phe total_adc tot_max_event_LSB (captured events only)\n";
  for (const auto& e : res.events) {
    f << static_cast<long>(e[0]) << " " << e[1] << " " << e[2] << " " << e[3] << " " << e[4]
      << " " << e[5] << " " << e[6] << " " << e[7] << " " << e[8] << "\n";
  }
}

void write_depth_hist(const std::string& dir, const SimResults& res) {
  std::ofstream f = open_file(dir, "depth_hist.dat");
  f << "# z_center_mm counts\n";
  for (size_t i = 0; i < res.depth_hist.size(); ++i) {
    f << (i + 0.5) * res.depth_bin_mm << " " << res.depth_hist[i] << "\n";
  }
}

void write_depth_model(const std::string& dir, const Config& cfg, const Gs20Material& mat,
                       const SimResults& res) {
  std::ofstream f = open_file(dir, "depth_model.dat");
  double sigma_mm = mat.macro_sigma_cm(cfg.neu.energy_eV) / 10.0;
  f << "# z_mm model_counts (exponential with Sigma from Li6 cross section, normalized to captures)\n";
  for (size_t i = 0; i < res.depth_hist.size(); ++i) {
    double z = (i + 0.5) * res.depth_bin_mm;
    f << z << " " << res.n_captured * sigma_mm * std::exp(-sigma_mm * z) * res.depth_bin_mm
      << "\n";
  }
}

void write_total_phe_hist(const std::string& dir, const SimResults& res) {
  std::ofstream f = open_file(dir, "total_phe_hist.dat");
  f << "# total_phe counts\n";
  for (size_t i = 0; i < res.total_phe_hist.size(); ++i) {
    if (res.total_phe_hist[i] > 0) f << i << " " << res.total_phe_hist[i] << "\n";
  }
}

void write_total_adc_hist(const std::string& dir, const SimResults& res) {
  std::ofstream f = open_file(dir, "total_adc_hist.dat");
  f << "# total_adc counts (sum over 64 A5202 channels, post-saturation)\n";
  for (size_t i = 0; i < res.total_adc_hist.size(); ++i) {
    if (res.total_adc_hist[i] > 0) f << i << " " << res.total_adc_hist[i] << "\n";
  }
}

void write_pixel_mean(const std::string& dir, const SimResults& res) {
  std::ofstream f = open_file(dir, "pixel_mean.dat");
  int n = 8;
  f << "# mean phe per pixel, 8 rows (y) x 8 cols (x), row-major, pixel index = row*8+col\n";
  for (int j = 0; j < n; ++j) {
    for (int i = 0; i < n; ++i) {
      double mean = res.n_captured > 0 ? res.pixel_sum[j * n + i] / res.n_captured : 0.0;
      f << mean << (i + 1 < n ? " " : "\n");
    }
  }
}

void write_pixel_adc_mean(const std::string& dir, const SimResults& res) {
  std::ofstream f = open_file(dir, "pixel_adc_mean.dat");
  int n = 8;
  f << "# mean ADC counts per A5202 channel, 8 rows (y) x 8 cols (x), row-major\n";
  for (int j = 0; j < n; ++j) {
    for (int i = 0; i < n; ++i) {
      double mean = res.n_captured > 0 ? res.pixel_adc_sum[j * n + i] / res.n_captured : 0.0;
      f << mean << (i + 1 < n ? " " : "\n");
    }
  }
}

void write_pixel_hist(const std::string& dir, const SimResults& res) {
  std::ofstream f = open_file(dir, "pixel_hist.dat");
  f << "# data sets separated by a double blank line; gnuplot index = row*8+col (pixel index)\n";
  f << "# each data set: phe counts\n";
  for (int k = 0; k < 64; ++k) {
    for (size_t p = 0; p < res.pixel_hist[k].size(); ++p) {
      if (res.pixel_hist[k][p] > 0) f << p << " " << res.pixel_hist[k][p] << "\n";
    }
    f << "\n\n";
  }
}

void write_pixel_adc_hist(const std::string& dir, const SimResults& res) {
  std::ofstream f = open_file(dir, "pixel_adc_hist.dat");
  f << "# data sets separated by a double blank line; gnuplot index = row*8+col (pixel index)\n";
  f << "# each data set: ADC counts per A5202 channel (multiphoton spectrum, peaks at n*ADC/phe)\n";
  for (int k = 0; k < 64; ++k) {
    for (size_t a = 0; a < res.pixel_adc_hist[k].size(); ++a) {
      if (res.pixel_adc_hist[k][a] > 0) f << a << " " << res.pixel_adc_hist[k][a] << "\n";
    }
    f << "\n\n";
  }
}

void write_pixel_tot_hist(const std::string& dir, const SimResults& res) {
  std::ofstream f = open_file(dir, "pixel_tot_hist.dat");
  f << "# data sets separated by a double blank line; gnuplot index = row*8+col (pixel index)\n";
  f << "# each data set: ToT per A5202 channel in LSB (9-bit, max 511)\n";
  for (int k = 0; k < 64; ++k) {
    for (size_t a = 0; a < res.pixel_tot_hist[k].size(); ++a) {
      if (res.pixel_tot_hist[k][a] > 0) f << a << " " << res.pixel_tot_hist[k][a] << "\n";
    }
    f << "\n\n";
  }
}

void write_ce_profiles(const std::string& dir, const OpticsMap& map) {
  {
    std::ofstream f = open_file(dir, "ce_vs_z.dat");
    f << "# z_center_mm collection_efficiency\n";
    for (size_t i = 0; i < map.ce_vs_z().size(); ++i) {
      f << map.z_centers()[i] << " " << map.ce_vs_z()[i] << "\n";
    }
  }
  {
    std::ofstream f = open_file(dir, "ce_vs_x.dat");
    f << "# x_center_mm collection_efficiency\n";
    for (size_t i = 0; i < map.ce_vs_x().size(); ++i) {
      f << map.x_centers()[i] << " " << map.ce_vs_x()[i] << "\n";
    }
  }
}

}  // namespace output

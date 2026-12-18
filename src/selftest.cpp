#include "selftest.h"

#include <cmath>
#include <iostream>

#include <cstdio>
#include <fstream>

#include "constants.h"
#include "gamma.h"
#include "neutron.h"
#include "nn.h"
#include "optics.h"
#include "reco.h"
#include "rng.h"
#include "sipm.h"

int run_selftest(const Config& cfg, const Gs20Material& mat, const FersA5202& fers) {
  int fails = 0;
  auto check = [&](bool ok, const char* name) {
    std::cout << (ok ? "PASS" : "FAIL") << ": " << name << "\n";
    if (!ok) ++fails;
  };

  Rng rng(123);
  const double t = cfg.geom.size_z_mm;
  const double E = cfg.neu.energy_eV;
  const double lambda = mat.mean_free_path_mm(E);
  check(std::fabs(lambda * mat.macro_sigma_cm(E) / 10.0 - 1.0) < 1e-12,
        "mean free path in mm is consistent with Sigma in cm-1");

  const long N = 400000;
  long cap = 0;
  double z_sum = 0.0;
  for (long i = 0; i < N; ++i) {
    double z = -lambda * std::log(1.0 - rng.uniform());
    z_sum += z;
    if (z <= t) ++cap;
  }
  double p_mc = static_cast<double>(cap) / N;
  double p_an = mat.capture_probability(t, E);
  double tol = 4.0 * std::sqrt(p_an * (1.0 - p_an) / N) + 1e-9;
  check(std::fabs(p_mc - p_an) < tol, "capture probability matches 1-exp(-Sigma*t)");
  check(std::fabs(z_sum / N - lambda) < 0.01 * lambda, "sampled interaction depth mean = mean free path");

  double n1 = 1.55, n2 = 1.46;
  double t_num = fresnel_transmittance(n1, n2, 1.0);
  double t_ana = 4.0 * n1 * n2 / ((n1 + n2) * (n1 + n2));
  check(std::fabs(t_num - t_ana) < 1e-12, "Fresnel transmittance at normal incidence");
  check(fresnel_transmittance(n1, 1.0, 0.5) == 0.0, "total internal reflection returns T=0");

  long bn = 0;
  const long NB = 200000;
  for (long i = 0; i < NB; ++i) bn += rng.binomial(100, 0.45);
  check(std::fabs(static_cast<double>(bn) / NB - 45.0) < 0.5, "binomial mean = n*p");

  SipmArray sipm(cfg);
  check(sipm.pixel_of(0.0, 0.0) == 36, "array center maps to a valid pixel");
  check(sipm.pixel_of(3.1, 0.0) == -1, "0.2 mm inter-pixel gap is inactive");
  check(sipm.pixel_of(13.0, 0.0) == -1, "outside array active area is lost");
  check(sipm.pixel_of(-11.9, -11.9) == 0, "corner maps to pixel 0");

  check(sipm.channel_of(0) == 47 && sipm.channel_of(63) == 21,
        "Hamamatsu panel map: physical pixel 0 -> A5202 channel 47, pixel 63 -> channel 21");
  {
    bool perm = true;
    std::array<bool, 64> seen{};
    for (int p = 0; p < 64; ++p) {
      int ch = sipm.channel_of(p);
      if (ch < 0 || ch > 63 || seen[ch]) perm = false;
      seen[ch] = true;
      if (sipm.pixel_of_channel(ch) != p) perm = false;
    }
    check(perm, "panel map is a permutation of 0..63 and inverse map round-trips");
  }

  Reconstructor rec(cfg);
  double cx = 0.0, cy = 0.0;
  std::array<double, 64> w{};
  check(!rec.centroid(w, cx, cy), "reco: zero weights give no centroid");
  w[27] = 1.0;
  w[36] = 1.0;
  check(rec.centroid(w, cx, cy) && std::fabs(cx) < 1e-12 && std::fabs(cy) < 1e-12,
        "reco CoG: symmetric pixel pair (27,36) centers on array middle (0,0)");
  w.fill(0.0);
  w[0] = 5.0;
  check(rec.centroid(w, cx, cy) && std::fabs(cx - (-11.2)) < 1e-9 && std::fabs(cy - (-11.2)) < 1e-9,
        "reco CoG: single corner pixel 0 centers on pixel center (-11.2,-11.2) mm");
  w.fill(0.0);
  w[27] = 3.0;
  w[36] = 1.0;
  check(rec.centroid(w, cx, cy) && std::fabs(cx - (-0.8)) < 1e-9 && std::fabs(cy - (-0.8)) < 1e-9,
        "reco CoG: 3:1 weights on pixels 27/36 give (3*(-1.6)+1*(1.6))/4 = -0.8 mm");
  check(sipm.pixel_of(0.0, 0.0) == 36 && sipm.channel_of(36) == 3,
        "true point (0,0) mm maps to A5202 channel 3 via the Hamamatsu panel map");
  {
    Config c2 = cfg;
    c2.opt.grid_x = 4;
    c2.opt.grid_y = 4;
    c2.opt.grid_z = 2;
    c2.opt.photons_per_cell = 400;
    OpticsMap m2;
    Rng rng3(9);
    m2.build(c2, [&](double x, double y) { return sipm.pixel_of(x, y); }, rng3);
    Reconstructor rec2(c2);
    rec2.attach_map(&m2);
    double tx = 3.0, ty = -2.0, tz = 2.0;
    double nph = 5931.0;
    OpticsCell cell = m2.response(tx, ty, tz);
    std::array<double, 64> obs{};
    for (int p = 0; p < 64; ++p) obs[p] = nph * c2.sipm.pde * cell.ce * cell.pix_prob[p];
    double mx = 0.0, my = 0.0;
    bool ok = rec2.ml_position(obs, nph, tz, 3.6, -1.4, mx, my);
    check(ok && std::fabs(mx - tx) < 0.3 && std::fabs(my - ty) < 0.3,
          "reco ML fit recovers a noiseless synthetic event at (3,-2) mm within 0.3 mm");
    const char* mpath = "optics_map_selftest.tmp";
    check(m2.save(mpath), "optics map saves to file");
    OpticsMap m3;
    check(m3.load(mpath), "optics map loads from file");
    OpticsCell a = m2.response(1.3, -0.7, 1.1);
    OpticsCell b = m3.response(1.3, -0.7, 1.1);
    check(std::fabs(a.ce - b.ce) < 1e-9 && std::fabs(a.pix_prob[36] - b.pix_prob[36]) < 1e-9,
          "loaded map gives identical response() as the built map");
    std::remove(mpath);
  }

  double q_phe = cfg.sipm.gain * phys::kElementaryCharge / 1e-12;
  check(std::fabs(fers.charge_per_phe_pC() - q_phe) < 1e-15, "charge per phe = gain * e");
  check(std::fabs(fers.charge_per_phe_pC() - 0.4005) < 1e-3,
        "charge per phe = 0.4 pC at gain 2.5e6");
  double g_hg = 15e-12 / (cfg.fers.cf_fF * 1e-15) * 1e-3;
  check(std::fabs(fers.preamp_gain_V_per_pC() - g_hg) < 1e-12, "preamp gain = (15 pF/Cf) mV/pC in HG");
  check(std::fabs(fers.preamp_gain_V_per_pC() - 0.1) < 1e-12,
        "HG gain at Cf=150 fF is 100 mV/pC = 0.1 V/pC");
  check(std::fabs(fers.charge_per_phe_pC() * fers.preamp_gain_V_per_pC() - 0.040) < 1e-3,
        "1 phe = 0.4 pC gives ~40 mV at HG Cf=150 fF");
  check(fers.adc_max() == (1 << cfg.fers.adc_bits) - 1, "ADC max = 2^bits - 1");
  check(std::fabs(fers.adc_per_phe() -
                  fers.charge_per_phe_pC() * fers.preamp_gain_V_per_pC() * cfg.fers.shaper_gain /
                      cfg.fers.adc_fs_V * fers.adc_max()) < 1e-9,
        "ADC per phe = Q * G / V_fs * ADCmax");
  Rng rng2(7);
  check(fers.phe_to_adc(rng2, 1) == std::lround(fers.adc_per_phe()),
        "1 phe converts to round(ADC/phe) with zero noise");
  check(fers.phe_to_adc(rng2, 1000000000L) == fers.adc_max(), "ADC saturates at full scale");
  check(fers.phe_to_adc(rng2, 0) == 0, "0 phe gives 0 ADC");

  check(fers.tot_max_counts() == 511, "9-bit ToT limit = 511 LSB");
  check(fers.tot_counts(0) == 0, "ToT = 0 LSB for zero charge");
  check(fers.tot_counts(static_cast<long>(cfg.fers.threshold_adc)) == 0,
        "ToT = 0 LSB at threshold (r = 1)");
  long t_low = fers.tot_counts(static_cast<long>(4 * cfg.fers.threshold_adc));
  long t_high = fers.tot_counts(static_cast<long>(8 * cfg.fers.threshold_adc));
  check(t_low > 0 && t_high > t_low, "ToT in LSB grows with amplitude above threshold");
  Config c9 = cfg;
  c9.fers.threshold_adc = 1.0;
  c9.fers.tot_lsb_ns = 0.01;
  FersA5202 f9(c9);
  check(f9.tot_counts(f9.adc_max()) == 511, "ToT clamped to 511 LSB (9 bits)");

  check(fers.apply_zs(static_cast<long>(cfg.fers.threshold_adc) - 1) == 0,
        "ZS zeroes ADC below threshold");
  check(fers.apply_zs(static_cast<long>(cfg.fers.threshold_adc)) ==
            static_cast<long>(cfg.fers.threshold_adc),
        "ZS keeps ADC at/above threshold");
  Config c0 = cfg;
  c0.fers.zero_suppress = false;
  FersA5202 f0(c0);
  check(f0.apply_zs(1) == 1, "ZS off keeps all ADC values");

  check(cfg.live.events == 100 && std::fabs(cfg.live.hz - 2.0) < 1e-12,
        "live mode defaults: 100 neutrons at 2 Hz");

  {
    const char* tmp = "nn_selftest_weights.tmp";
    {
      std::ofstream w(tmp);
      w << "64 8 2\n";
      for (int j = 0; j < 8; ++j) {
        for (int i = 0; i < 64; ++i) w << (i == j ? 1.0 : 0.0) << " ";
        w << "\n";
      }
      for (int j = 0; j < 8; ++j) w << 0.0 << " ";
      w << "\n";
      for (int j = 0; j < 8; ++j) w << (j == 0 ? 3.2 : 0.0) << " ";
      w << "\n";
      for (int j = 0; j < 8; ++j) w << (j == 1 ? -1.6 : 0.0) << " ";
      w << "\n";
      w << "0 0\n";
    }
    NnReco nn;
    check(nn.load(tmp, 8191.0, 511.0, 4.0) && nn.ready() && nn.in_dim() == 64,
          "NN weights file loads (64-8-2 MLP)");
    std::array<double, 129> in{};
    in[0] = 8191.0;
    in[1] = 8191.0;
    double nx = 0.0, ny = 0.0;
    nn.forward(in, nx, ny);
    check(std::isfinite(nx) && std::isfinite(ny) && std::fabs(nx - 3.2) < 1e-9 &&
              std::fabs(ny - (-1.6)) < 1e-9,
          "NN forward pass computes correctly on a synthetic 64-input");
    std::remove(tmp);
    {
      const char* tmp2 = "nn_selftest_weights128.tmp";
      {
        std::ofstream w(tmp2);
        w << "128 8 2\n";
        for (int j = 0; j < 8; ++j) {
          for (int i = 0; i < 128; ++i) w << (i == j ? 1.0 : 0.0) << " ";
          w << "\n";
        }
        for (int j = 0; j < 8; ++j) w << 0.0 << " ";
        w << "\n";
        for (int j = 0; j < 8; ++j) w << (j == 0 ? 3.2 : 0.0) << " ";
        w << "\n";
        for (int j = 0; j < 8; ++j) w << (j == 1 ? -1.6 : 0.0) << " ";
        w << "\n";
        w << "0 0\n";
      }
      NnReco nn2;
      check(nn2.load(tmp2, 8191.0, 511.0, 4.0) && nn2.ready() && nn2.in_dim() == 128,
            "NN weights file loads (128-8-2 MLP, ADC+ToT)");
      std::array<double, 129> in2{};
      in2[0] = 8191.0;
      in2[1] = 8191.0;
      double ax = 0.0, ay = 0.0;
      nn2.forward(in2, ax, ay);
      check(std::isfinite(ax) && std::isfinite(ay) && std::fabs(ax - 3.2) < 1e-9 &&
                std::fabs(ay - (-1.6)) < 1e-9,
            "NN forward pass computes correctly on a synthetic 128-input");
      std::remove(tmp2);
    }
    {
      const char* tmp3 = "nn_selftest_weights129.tmp";
      {
        std::ofstream w(tmp3);
        w << "129 8 2\n";
        for (int j = 0; j < 8; ++j) {
          for (int i = 0; i < 129; ++i) w << (i == j ? 1.0 : 0.0) << " ";
          w << "\n";
        }
        for (int j = 0; j < 8; ++j) w << 0.0 << " ";
        w << "\n";
        for (int j = 0; j < 8; ++j) w << (j == 0 ? 3.2 : 0.0) << " ";
        w << "\n";
        for (int j = 0; j < 8; ++j) w << (j == 1 ? -1.6 : 0.0) << " ";
        w << "\n";
        w << "0 0\n";
      }
      NnReco nn3;
      check(nn3.load(tmp3, 8191.0, 511.0, 4.0) && nn3.ready() && nn3.in_dim() == 129,
            "NN weights file loads (129-8-2 MLP, ADC+ToT+z)");
      std::array<double, 129> in3{};
      in3[0] = 8191.0;
      in3[1] = 8191.0;
      in3[128] = 2.0;
      double zx = 0.0, zy = 0.0;
      nn3.forward(in3, zx, zy);
      check(std::isfinite(zx) && std::isfinite(zy) && std::fabs(zx - 3.2) < 1e-9 &&
                std::fabs(zy - (-1.6)) < 1e-9,
            "NN forward pass computes correctly on a synthetic 129-input (with z)");
      std::remove(tmp3);
    }
  }

  {
    Config ca = cfg;
    ca.absorber.enabled = true;
    ca.absorber.hole_diameter_mm = 2.0;
    ca.absorber.hole_x_mm = 3.0;
    ca.absorber.hole_y_mm = -2.0;
    NeutronSource src(ca, mat, rng);
    bool all_in = true;
    long n_through = 0;
    const long NT = 20000;
    for (long i = 0; i < NT; ++i) {
      NeutronTrack t = src.next();
      if (!t.through_hole) continue;
      ++n_through;
      double dx = t.x_mm - 3.0, dy = t.y_mm - (-2.0);
      if (std::sqrt(dx * dx + dy * dy) > 1.0 + 1e-9) all_in = false;
    }
    double frac = 3.14159265358979 * 1.0 * 1.0 / (24.0 * 24.0);
    check(all_in && n_through > 0, "absorber: all transmitted neutrons are inside the hole");
    check(std::fabs(static_cast<double>(n_through) / NT - frac) < 0.02,
          "absorber: transmitted fraction ~ hole area / face area");
  }

  {
    check(std::fabs(kn_total_barns(1.0) - 0.211) < 0.02, "Klein-Nishina total at 1 MeV ~ 0.21 barn/e");
    check(mu_glass_cm2g(10e3) > mu_glass_cm2g(1e6) && mu_si_cm2g(10e3) > mu_si_cm2g(1e6),
          "attenuation decreases with energy (photoelectric dominates soft X-rays)");
    check(mu_glass_cm2g(10e6) > kn_total_barns(10.0) * 0.6022 * 0.5,
          "pair production adds above the Compton floor at 10 MeV");
    Config cg = cfg;
    cg.gamma.per_event = 1;
    cg.gamma.e_min_eV = 1e3;
    cg.gamma.e_max_eV = 1e6;
    cg.gamma.spectral_index = 2.0;
    GammaSource gs(cg, rng);
    double s1 = 0.0;
    const long NG = 20000;
    for (long i = 0; i < NG; ++i) s1 += gs.sample_energy_eV();
    double mean_an = 1e3 * 1e6 * std::log(1e6 / 1e3) / (1e6 - 1e3);  // index-2 power-law mean
    check(std::fabs(s1 / NG - mean_an) / mean_an < 0.05, "gamma power-law spectrum mean matches E^-2");
    long nd = 0, ng = 0, ne = 0;
    for (long i = 0; i < NG; ++i) {
      GammaHit h = gs.next();
      if (h.channel == -1) ++nd;
      else if (h.channel == 0) ++ng;
      else ++ne;
    }
    check(nd + ng + ne == NG && nd > 0 && ng > 0, "gamma hits split into direct SiPM / GS20 / escaped");
  }

  return fails == 0 ? 0 : 1;
}

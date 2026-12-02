#include "selftest.h"

#include <cmath>
#include <iostream>

#include "constants.h"
#include "optics.h"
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

  return fails == 0 ? 0 : 1;
}

#include "fers.h"

#include <cmath>

#include "constants.h"

namespace {
double fast_shaper_shape(double t_ns, double tp_ns) {
  double x = t_ns / tp_ns;
  return x * x * std::exp(2.0 * (1.0 - x));
}
}  // namespace

FersA5202::FersA5202(const Config& cfg) : cfg_(cfg.fers), sipm_gain_(cfg.sipm.gain) {}

double FersA5202::charge_per_phe_pC() const {
  return sipm_gain_ * phys::kElementaryCharge / 1e-12;
}

double FersA5202::preamp_gain_V_per_pC() const {
  double numerator = cfg_.hg ? 15e-12 : 1.5e-12;
  return numerator / (cfg_.cf_fF * 1e-15) * 1e-3;
}

int FersA5202::adc_max() const {
  return (1 << cfg_.adc_bits) - 1;
}

double FersA5202::adc_per_phe() const {
  double v = charge_per_phe_pC() * preamp_gain_V_per_pC() * cfg_.shaper_gain;
  return v / cfg_.adc_fs_V * adc_max();
}

int FersA5202::tot_max_counts() const {
  return (1 << cfg_.tot_bits) - 1;
}

long FersA5202::tot_counts(long adc) const {
  if (adc <= 0) return 0;
  double r = cfg_.threshold_adc / static_cast<double>(adc);
  if (r >= 1.0) return 0;
  if (r <= 0.0 || cfg_.tot_lsb_ns <= 0.0) return tot_max_counts();
  double tp = cfg_.fast_shaper_ns;
  double lo = 0.0, hi = tp;
  for (int i = 0; i < 80; ++i) {
    double mid = 0.5 * (lo + hi);
    if (fast_shaper_shape(mid, tp) < r) lo = mid; else hi = mid;
  }
  double t1 = 0.5 * (lo + hi);
  double lo2 = tp, hi2 = tp;
  while (fast_shaper_shape(hi2, tp) > r && hi2 < 1e12) hi2 *= 2.0;
  for (int i = 0; i < 80; ++i) {
    double mid = 0.5 * (lo2 + hi2);
    if (fast_shaper_shape(mid, tp) > r) lo2 = mid; else hi2 = mid;
  }
  double t2 = 0.5 * (lo2 + hi2);
  long counts = std::lround((t2 - t1) / cfg_.tot_lsb_ns);
  if (counts > tot_max_counts()) counts = tot_max_counts();
  if (counts < 0) counts = 0;
  return counts;
}

long FersA5202::apply_zs(long adc) const {
  if (cfg_.zero_suppress && adc < cfg_.threshold_adc) return 0;
  return adc;
}

long FersA5202::phe_to_adc(Rng& rng, long phe) const {
  if (phe <= 0) return 0;
  double v = static_cast<double>(phe) * charge_per_phe_pC() * preamp_gain_V_per_pC() *
             cfg_.shaper_gain;
  double counts = v / cfg_.adc_fs_V * adc_max();
  if (cfg_.noise_lsb > 0.0) counts += rng.gaussian(cfg_.noise_lsb);
  long adc = std::lround(counts);
  if (adc < 0) adc = 0;
  if (adc > adc_max()) adc = adc_max();
  return adc;
}

#pragma once

#include <array>

#include "config.h"
#include "rng.h"

class SipmArray {
public:
  explicit SipmArray(const Config& cfg) : cfg_(cfg.sipm) {
    panel_map_ = cfg_.panel_map;
    for (int p = 0; p < 64; ++p) inverse_map_[panel_map_[p]] = p;
  }

  double half_span_mm() const { return cfg_.n_pixels * cfg_.pitch_mm / 2.0; }

  int pixel_of(double x_mm, double y_mm) const {
    double half = half_span_mm();
    double u = x_mm + half;
    double v = y_mm + half;
    if (u < 0.0 || u >= 2.0 * half || v < 0.0 || v >= 2.0 * half) return -1;
    int i = static_cast<int>(u / cfg_.pitch_mm);
    int j = static_cast<int>(v / cfg_.pitch_mm);
    double lu = u - i * cfg_.pitch_mm;
    double lv = v - j * cfg_.pitch_mm;
    if (lu >= cfg_.active_mm || lv >= cfg_.active_mm) return -1;
    return j * cfg_.n_pixels + i;
  }

  long detect(Rng& rng, long n_photons) const {
    return rng.binomial(n_photons, cfg_.pde);
  }

  int channel_of(int pixel) const { return panel_map_[pixel]; }

  int pixel_of_channel(int channel) const { return inverse_map_[channel]; }

private:
  Config::Sipm cfg_;
  std::array<int, 64> panel_map_{};
  std::array<int, 64> inverse_map_{};
};

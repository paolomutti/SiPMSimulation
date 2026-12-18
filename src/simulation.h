#pragma once

#include <array>
#include <vector>

#include "config.h"
#include "fers.h"
#include "material.h"
#include <functional>
#include "optics.h"
#include "reco.h"
#include "rng.h"
#include "sipm.h"

struct SimResults {
  long n_events = 0;
  long n_captured = 0;
  long n_transmitted = 0;
  long n_absorbed = 0;
  double depth_bin_mm = 0.05;
  std::vector<long> depth_hist;
  std::vector<long> total_phe_hist;
  std::vector<long> total_adc_hist;
  std::array<std::vector<long>, 64> pixel_hist;
  std::array<std::vector<long>, 64> pixel_adc_hist;
  std::array<std::vector<long>, 64> pixel_tot_hist;
  std::array<double, 64> pixel_sum{};
  std::array<double, 64> pixel_adc_sum{};
  std::array<double, 64> pixel_tot_sum{};
  long gamma_n = 0;
  long gamma_direct = 0;
  long gamma_gs20 = 0;
  long gamma_escaped = 0;
  std::vector<long> gamma_dep_hist;  // deposited energy, 0.05 MeV bins up to 10 MeV
  std::vector<std::array<double, 9>> events;
  std::vector<RecoEvent> reco;
  std::vector<std::array<long, 128>> nn_adc;  // [0..63] ADC, [64..127] ToT, per A5202 channel
};

class Simulation {
public:
  Simulation(const Config& cfg, Rng& rng, const Gs20Material& mat, const SipmArray& sipm,
             const OpticsMap& map, const FersA5202& fers);
  SimResults run(const std::function<void(long, double, double, const std::array<long, 65>&,
                                          const std::array<long, 64>&)>& live_cb = {});

private:
  Config cfg_;
  Rng& rng_;
  Gs20Material mat_;
  SipmArray sipm_;
  const OpticsMap& map_;
  FersA5202 fers_;
  Reconstructor reco_;
};

#pragma once

#include "config.h"
#include "rng.h"

class Scintillation {
public:
  explicit Scintillation(const Config& cfg) : cfg_(cfg) {}

  double photons_per_MeV() const {
    return cfg_.light.yield_ph_per_MeV * cfg_.light.quench_factor;
  }
  double mean_photons_per_capture() const {
    return photons_per_MeV() * cfg_.reaction.q_value_MeV;
  }
  long sample_photons(Rng& rng, double E_dep_MeV) const {
    return rng.poisson(photons_per_MeV() * E_dep_MeV);
  }

private:
  Config cfg_;
};

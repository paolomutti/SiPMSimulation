#pragma once

#include "config.h"
#include "material.h"
#include "rng.h"

struct NeutronTrack {
  double x_mm = 0.0;
  double y_mm = 0.0;
  double z_mm = 0.0;
  double energy_eV = 0.0;
  bool captured = false;
  bool through_hole = true;
};

class NeutronSource {
public:
  NeutronSource(const Config& cfg, const Gs20Material& mat, Rng& rng);
  NeutronTrack next();

private:
  Config cfg_;
  Gs20Material mat_;
  Rng& rng_;
};

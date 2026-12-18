#pragma once

#include "config.h"
#include "rng.h"

struct GammaHit {
  double energy_eV = 0.0;
  double x_mm = 0.0, y_mm = 0.0, z_mm = 0.0;
  double dep_eV = 0.0;
  int channel = -1;  // -2: escaped without interacting; -1: direct SiPM hit; >=0: GS20 scintillation pixel channel
};

double kn_total_barns(double E_MeV);
double mu_glass_cm2g(double E_eV);
double mu_si_cm2g(double E_eV);
double sample_compton_deposit_eV(double E_eV, Rng& rng);

class GammaSource {
public:
  GammaSource(const Config& cfg, Rng& rng);
  double sample_energy_eV();
  GammaHit next();

private:
  Config cfg_;
  Rng& rng_;
};

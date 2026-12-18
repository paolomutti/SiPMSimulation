#include "gamma.h"

#include <cmath>

double kn_total_barns(double E_MeV) {
  const double sigT = 0.665245873;  // Thomson cross section [barn]
  const double a = E_MeV / 0.51099895;  // E / mec^2
  if (a <= 0.0) return sigT;
  const double l = std::log(1.0 + 2.0 * a);
  return 0.75 * sigT *
         ((1.0 + a) / (a * a * a) * (2.0 * a * (1.0 + a) / (1.0 + 2.0 * a) - l) + l / (2.0 * a) -
          (1.0 + 3.0 * a) / ((1.0 + 2.0 * a) * (1.0 + 2.0 * a)));
}

double mu_glass_cm2g(double E_eV) {
  const double E = E_eV / 1e6;  // MeV
  if (E <= 0.0) return 1e9;
  // photoelectric (SiO2-like, Z_eff ~ 11): ~25 cm^2/g at 10 keV, ~E^-2.5
  double pe = 25.0 * std::pow(0.01 / E, 2.5);
  // Compton: Klein-Nishina per electron, Z/A = 0.5 for SiO2
  double comp = kn_total_barns(E) * 0.6022 * 0.5;
  // pair production above 1.022 MeV
  double pair = (E > 1.022) ? 0.02 * (E - 1.022) / 8.978 : 0.0;
  return pe + comp + pair;
}

double mu_si_cm2g(double E_eV) {
  const double E = E_eV / 1e6;
  if (E <= 0.0) return 1e9;
  double pe = 40.0 * std::pow(0.01 / E, 3.0);  // Si, Z = 14
  double comp = kn_total_barns(E) * 0.6022 * 0.5;
  double pair = (E > 1.022) ? 0.02 * (E - 1.022) / 8.978 : 0.0;
  return pe + comp + pair;
}

double sample_compton_deposit_eV(double E_eV, Rng& rng) {
  const double E = E_eV / 1e6;  // MeV
  const double alpha = E / 0.51099895;  // E / mec^2
  const double xmax = 2.0 * E / (1.0 + 2.0 * E);
  // sample x = T/E by rejection from the Klein-Nishina differential in x:
  // f(x) ~ (1/(1-x)^2) * (1 - x + x^2/(1-x) * (1+2E)/(2E) ... ) -- use angular form:
  // sample cos(theta) with pdf ~ (1+c^2) / (1+alpha*(1-c))^2, then T = E*(1-c)/(1+alpha*(1-c))
  for (int it = 0; it < 1000; ++it) {
    double c = 2.0 * rng.uniform() - 1.0;
    double w = (1.0 + c * c) / ((1.0 + alpha * (1.0 - c)) * (1.0 + alpha * (1.0 - c)));
    if (rng.uniform() * 2.0 < w) {
      double T = E * (1.0 - c) / (1.0 + alpha * (1.0 - c));
      if (T >= 0.0 && T <= xmax * E + 1e-9) return T * 1e6;
    }
  }
  return xmax * E * 1e6;  // fallback: max deposit
}

GammaSource::GammaSource(const Config& cfg, Rng& rng) : cfg_(cfg), rng_(rng) {}

double GammaSource::sample_energy_eV() {
  // power law dN/dE ~ E^-index in [e_min, e_max]
  const double s = cfg_.gamma.spectral_index;
  const double emin = cfg_.gamma.e_min_eV, emax = cfg_.gamma.e_max_eV;
  if (std::fabs(s - 1.0) < 1e-9) return emin * std::pow(emax / emin, rng_.uniform());
  double u = rng_.uniform();
  return std::pow(std::pow(emin, 1.0 - s) + u * (std::pow(emax, 1.0 - s) - std::pow(emin, 1.0 - s)),
                  1.0 / (1.0 - s));
}

GammaHit GammaSource::next() {
  GammaHit h;
  h.energy_eV = sample_energy_eV();
  h.x_mm = rng_.uniform(-cfg_.geom.size_x_mm / 2.0, cfg_.geom.size_x_mm / 2.0);
  h.y_mm = rng_.uniform(-cfg_.geom.size_y_mm / 2.0, cfg_.geom.size_y_mm / 2.0);
  const double E = h.energy_eV;

  // channel 1: direct interaction in the SiPM silicon (thin -> prob low at high E)
  const double rho_si = 2.33;  // g/cm3
  const double t_cm = cfg_.gamma.si_thickness_um * 1e-4;
  const double p_direct = 1.0 - std::exp(-mu_si_cm2g(E) * rho_si * t_cm);

  if (rng_.uniform() < p_direct) {
    // Compton-dominated deposit in Si; photoelectric at low E deposits all
    double dep;
    const double pe_frac = (mu_si_cm2g(E) > 0.0)
        ? 40.0 * std::pow(0.01 / (E / 1e6), 3.0) / mu_si_cm2g(E)
        : 0.0;
    if (rng_.uniform() < pe_frac)
      dep = E;
    else
      dep = sample_compton_deposit_eV(E, rng_);
    h.dep_eV = dep;
    h.channel = -1;
    return h;
  }

  // channel 2: interaction in the GS20 glass (front face, +z)
  const double rho_g = cfg_.mat.density_g_cm3;
  const double mu_g = mu_glass_cm2g(E) * rho_g;  // cm-1
  const double thick_cm = cfg_.geom.size_z_mm / 10.0;
  if (rng_.uniform() < 1.0 - std::exp(-mu_g * thick_cm)) {
    double z_cm = -std::log(1.0 - rng_.uniform()) / mu_g;
    h.z_mm = z_cm * 10.0;
    if (h.z_mm > cfg_.geom.size_z_mm) {
      h.channel = -2;
      return h;
    }
    double pe_frac = 25.0 * std::pow(0.01 / (E / 1e6), 2.5) / mu_glass_cm2g(E);
    double pair_frac = (E / 1e6 > 1.022)
        ? 0.02 * (E / 1e6 - 1.022) / 8.978 / mu_glass_cm2g(E)
        : 0.0;
    double u = rng_.uniform();
    if (u < pe_frac)
      h.dep_eV = E;
    else if (u < pe_frac + pair_frac)
      h.dep_eV = E;
    else
      h.dep_eV = sample_compton_deposit_eV(E, rng_);
    h.channel = 0;  // GS20 scintillation; pixel chosen via optics map at (x,y,z)
    return h;
  }
  h.channel = -2;  // escaped
  return h;
}

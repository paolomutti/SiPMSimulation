#pragma once

#include <cmath>

#include "config.h"
#include "constants.h"

class Gs20Material {
public:
  explicit Gs20Material(const Config::Material& cfg) : cfg_(cfg) {}

  double li6_density_cm3() const { return cfg_.li_total_cm3 * cfg_.li6_enrichment; }
  double li7_density_cm3() const { return cfg_.li_total_cm3 * (1.0 - cfg_.li6_enrichment); }

  double sigma_li6_b(double energy_eV) const {
    return cfg_.sigma_li6_thermal_b * std::sqrt(phys::kThermalEnergyEV / energy_eV);
  }
  double sigma_li6_cm2(double energy_eV) const {
    return sigma_li6_b(energy_eV) * phys::kBarnCm2;
  }
  double macro_sigma_cm(double energy_eV) const {
    return li6_density_cm3() * sigma_li6_cm2(energy_eV);
  }
  double mean_free_path_mm(double energy_eV) const {
    return 10.0 / macro_sigma_cm(energy_eV);
  }
  double capture_probability(double thickness_mm, double energy_eV) const {
    return 1.0 - std::exp(-macro_sigma_cm(energy_eV) * thickness_mm / 10.0);
  }
  double li_mass_fraction() const {
    double m_eff = cfg_.li6_enrichment * phys::kLi6MassG + (1.0 - cfg_.li6_enrichment) * phys::kLi7MassG;
    return cfg_.li_total_cm3 * m_eff / (cfg_.density_g_cm3 * phys::kAvogadro);
  }

private:
  Config::Material cfg_;
};

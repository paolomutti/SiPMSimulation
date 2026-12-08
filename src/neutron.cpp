#include "neutron.h"

#include <cmath>

#include <cmath>

NeutronSource::NeutronSource(const Config& cfg, const Gs20Material& mat, Rng& rng)
    : cfg_(cfg), mat_(mat), rng_(rng) {}

NeutronTrack NeutronSource::next() {
  NeutronTrack tr;
  tr.energy_eV = cfg_.neu.energy_eV;
  tr.x_mm = rng_.uniform(-cfg_.geom.size_x_mm / 2.0, cfg_.geom.size_x_mm / 2.0);
  tr.y_mm = rng_.uniform(-cfg_.geom.size_y_mm / 2.0, cfg_.geom.size_y_mm / 2.0);
  if (cfg_.absorber.enabled) {
    double dx = tr.x_mm - cfg_.absorber.hole_x_mm;
    double dy = tr.y_mm - cfg_.absorber.hole_y_mm;
    tr.through_hole = std::sqrt(dx * dx + dy * dy) <= cfg_.absorber.hole_diameter_mm / 2.0;
    if (!tr.through_hole) return tr;
  }
  double lambda_mm = mat_.mean_free_path_mm(tr.energy_eV);
  tr.z_mm = -lambda_mm * std::log(1.0 - rng_.uniform());
  tr.captured = tr.z_mm <= cfg_.geom.size_z_mm;
  return tr;
}

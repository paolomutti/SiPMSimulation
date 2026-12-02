#pragma once

#include <array>
#include <functional>
#include <vector>

#include "config.h"
#include "rng.h"

using PixelMapper = std::function<int(double, double)>;

struct OpticsCell {
  double ce = 0.0;
  std::array<double, 65> pix_prob{};
  std::array<double, 66> suffix{};
};

class OpticsMap {
public:
  void build(const Config& cfg, const PixelMapper& mapper, Rng& rng);
  const OpticsCell& cell_at(double x, double y, double z) const;

  const std::vector<double>& ce_vs_z() const { return ce_vs_z_; }
  const std::vector<double>& ce_vs_x() const { return ce_vs_x_; }
  const std::vector<double>& z_centers() const { return z_centers_; }
  const std::vector<double>& x_centers() const { return x_centers_; }
  double mean_ce() const { return mean_ce_; }

private:
  int index(int ix, int iy, int iz) const { return (iz * ny_ + iy) * nx_ + ix; }

  Config cfg_;
  int nx_ = 0, ny_ = 0, nz_ = 0;
  std::vector<OpticsCell> cells_;
  std::vector<double> ce_vs_z_, ce_vs_x_, z_centers_, x_centers_;
  double mean_ce_ = 0.0;
};

double fresnel_transmittance(double n1, double n2, double cos_i);
double coupling_transmittance(double n1, double n2, double n3, double cos_i);
bool transport_one_photon(const Config& cfg, Rng& rng, double x, double y, double z,
                          double& exit_x, double& exit_y);

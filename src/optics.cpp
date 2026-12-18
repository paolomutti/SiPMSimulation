#include "optics.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>

namespace {

double clampd(double v, double lo, double hi) { return std::max(lo, std::min(hi, v)); }

Vec3 specular_reflect(const Vec3& d, const Vec3& n) {
  double k = 2.0 * (d.x * n.x + d.y * n.y + d.z * n.z);
  return {d.x - k * n.x, d.y - k * n.y, d.z - k * n.z};
}

}  // namespace

double fresnel_transmittance(double n1, double n2, double cos_i) {
  double sin_i = std::sqrt(std::max(0.0, 1.0 - cos_i * cos_i));
  double sin_t = (n1 / n2) * sin_i;
  if (sin_t >= 1.0) return 0.0;
  double cos_t = std::sqrt(1.0 - sin_t * sin_t);
  double rs = (n1 * cos_i - n2 * cos_t) / (n1 * cos_i + n2 * cos_t);
  double rp = (n1 * cos_t - n2 * cos_i) / (n1 * cos_t + n2 * cos_i);
  double r = 0.5 * (rs * rs + rp * rp);
  return 1.0 - r;
}

double coupling_transmittance(double n1, double n2, double n3, double cos_i) {
  double sin_i = std::sqrt(std::max(0.0, 1.0 - cos_i * cos_i));
  double sin_2 = (n1 / n2) * sin_i;
  if (sin_2 >= 1.0) return 0.0;
  double cos_2 = std::sqrt(1.0 - sin_2 * sin_2);
  double sin_3 = (n2 / n3) * sin_2;
  if (sin_3 >= 1.0) return 0.0;
  double t1 = fresnel_transmittance(n1, n2, cos_i);
  double t2 = fresnel_transmittance(n2, n3, cos_2);
  return t1 * t2;
}

bool transport_one_photon(const Config& cfg, Rng& rng, double x, double y, double z,
                          double& exit_x, double& exit_y) {
  const double hx = cfg.geom.size_x_mm / 2.0;
  const double hy = cfg.geom.size_y_mm / 2.0;
  const double hz = cfg.geom.size_z_mm;

  Vec3 d = rng.isotropic();
  double px = x, py = y, pz = z;

  for (int step = 0; step < cfg.opt.max_steps; ++step) {
    double t_best = std::numeric_limits<double>::infinity();
    int face = -1;
    if (d.x > 1e-12) {
      double t = (hx - px) / d.x;
      if (t > 0.0 && t < t_best) { t_best = t; face = 0; }
    } else if (d.x < -1e-12) {
      double t = (-hx - px) / d.x;
      if (t > 0.0 && t < t_best) { t_best = t; face = 1; }
    }
    if (d.y > 1e-12) {
      double t = (hy - py) / d.y;
      if (t > 0.0 && t < t_best) { t_best = t; face = 2; }
    } else if (d.y < -1e-12) {
      double t = (-hy - py) / d.y;
      if (t > 0.0 && t < t_best) { t_best = t; face = 3; }
    }
    if (d.z > 1e-12) {
      double t = (hz - pz) / d.z;
      if (t > 0.0 && t < t_best) { t_best = t; face = 4; }
    } else if (d.z < -1e-12) {
      double t = (0.0 - pz) / d.z;
      if (t > 0.0 && t < t_best) { t_best = t; face = 5; }
    }
    if (face < 0) return false;

    if (rng.uniform() > std::exp(-t_best / cfg.mat.attenuation_length_mm)) return false;

    px = clampd(px + d.x * t_best, -hx, hx);
    py = clampd(py + d.y * t_best, -hy, hy);
    pz = clampd(pz + d.z * t_best, 0.0, hz);

    if (face == 4) {
      double t_coupling = coupling_transmittance(cfg.mat.n_glass, cfg.opt.n_grease,
                                                  cfg.opt.n_sipm, d.z);
      if (rng.uniform() < t_coupling) {
        exit_x = px;
        exit_y = py;
        return true;
      }
      d.z = -d.z;
    } else {
      const double r_face = (face == 5) ? cfg.opt.back_reflectivity : cfg.opt.side_reflectivity;
      if (rng.uniform() >= r_face) return false;
      Vec3 n;
      switch (face) {
        case 0: n = {-1, 0, 0}; break;
        case 1: n = {1, 0, 0}; break;
        case 2: n = {0, -1, 0}; break;
        case 3: n = {0, 1, 0}; break;
        default: n = {0, 0, 1}; break;
      }
      if (cfg.opt.reflector_diffuse) {
        d = rng.cosine_hemisphere(n);
      } else {
        d = specular_reflect(d, n);
      }
    }
  }
  return false;
}

void OpticsMap::build(const Config& cfg, const PixelMapper& mapper, Rng& rng) {
  cfg_ = cfg;
  nx_ = cfg.opt.grid_x;
  ny_ = cfg.opt.grid_y;
  nz_ = cfg.opt.grid_z;
  cells_.assign(static_cast<size_t>(nx_) * ny_ * nz_, OpticsCell{});

  const double sx = cfg.geom.size_x_mm;
  const double sy = cfg.geom.size_y_mm;
  const double sz = cfg.geom.size_z_mm;

  ce_vs_z_.assign(nz_, 0.0);
  ce_vs_x_.assign(nx_, 0.0);
  z_centers_.assign(nz_, 0.0);
  x_centers_.assign(nx_, 0.0);
  std::vector<long> cnt_z(nz_, 0), cnt_x(nx_, 0);
  double ce_sum = 0.0;

  for (int iz = 0; iz < nz_; ++iz) {
    double cz = (iz + 0.5) * sz / nz_;
    z_centers_[iz] = cz;
    for (int iy = 0; iy < ny_; ++iy) {
      double cy = -sy / 2.0 + (iy + 0.5) * sy / ny_;
      for (int ix = 0; ix < nx_; ++ix) {
        double cx = -sx / 2.0 + (ix + 0.5) * sx / nx_;
        x_centers_[ix] = cx;

        OpticsCell& cell = cells_[index(ix, iy, iz)];
        long escaped = 0;
        std::array<long, 65> cnt{};
        for (int p = 0; p < cfg.opt.photons_per_cell; ++p) {
          double ex, ey;
          if (transport_one_photon(cfg, rng, cx, cy, cz, ex, ey)) {
            ++escaped;
            int pix = mapper(ex, ey);
            ++cnt[pix < 0 ? 64 : pix];
          }
        }
        cell.ce = cfg.opt.photons_per_cell > 0
                      ? static_cast<double>(escaped) / cfg.opt.photons_per_cell
                      : 0.0;
        double norm = escaped > 0 ? static_cast<double>(escaped) : 1.0;
        for (int k = 0; k < 65; ++k) cell.pix_prob[k] = cnt[k] / norm;
        cell.suffix[65] = 0.0;
        for (int k = 64; k >= 0; --k) cell.suffix[k] = cell.pix_prob[k] + cell.suffix[k + 1];
        double s0 = cell.suffix[0];
        if (s0 > 0.0) {
          for (int k = 0; k < 65; ++k) cell.pix_prob[k] /= s0;
          for (int k = 0; k <= 65; ++k) cell.suffix[k] /= s0;
        }

        ce_vs_z_[iz] += cell.ce;
        cnt_z[iz] += 1;
        ce_vs_x_[ix] += cell.ce;
        cnt_x[ix] += 1;
        ce_sum += cell.ce;
      }
    }
  }
  for (int iz = 0; iz < nz_; ++iz) ce_vs_z_[iz] /= cnt_z[iz];
  for (int ix = 0; ix < nx_; ++ix) ce_vs_x_[ix] /= cnt_x[ix];
  mean_ce_ = cells_.empty() ? 0.0 : ce_sum / cells_.size();
}

bool OpticsMap::save(const std::string& path) const {
  std::ofstream f(path);
  if (!f) return false;
  f << "# optics map: nx ny nz sx sy sz, then per cell: ce pix_prob[0..64]\n";
  f << nx_ << " " << ny_ << " " << nz_ << " " << cfg_.geom.size_x_mm << " "
    << cfg_.geom.size_y_mm << " " << cfg_.geom.size_z_mm << "\n";
  f << std::setprecision(17);
  for (const auto& c : cells_) {
    f << c.ce;
    for (int k = 0; k < 65; ++k) f << " " << c.pix_prob[k];
    f << "\n";
  }
  return static_cast<bool>(f);
}

bool OpticsMap::load(const std::string& path) {
  std::ifstream f(path);
  if (!f) return false;
  std::string comment;
  std::getline(f, comment);
  int nx = 0, ny = 0, nz = 0;
  double sx = 0.0, sy = 0.0, sz = 0.0;
  f >> nx >> ny >> nz >> sx >> sy >> sz;
  if (!f || nx <= 0 || ny <= 0 || nz <= 0) return false;
  cfg_.opt.grid_x = nx;
  cfg_.opt.grid_y = ny;
  cfg_.opt.grid_z = nz;
  cfg_.geom.size_x_mm = sx;
  cfg_.geom.size_y_mm = sy;
  cfg_.geom.size_z_mm = sz;
  nx_ = nx;
  ny_ = ny;
  nz_ = nz;
  cells_.assign(static_cast<size_t>(nx_) * ny_ * nz_, OpticsCell{});
  for (auto& c : cells_) {
    if (!(f >> c.ce)) return false;
    for (int k = 0; k < 65; ++k)
      if (!(f >> c.pix_prob[k])) return false;
    c.suffix[65] = 0.0;
    for (int k = 64; k >= 0; --k) c.suffix[k] = c.pix_prob[k] + c.suffix[k + 1];
    double s0 = c.suffix[0];
    if (s0 > 0.0) {
      for (int k = 0; k < 65; ++k) c.pix_prob[k] /= s0;
      for (int k = 0; k <= 65; ++k) c.suffix[k] /= s0;
    }
  }
  ce_vs_z_.assign(nz_, 0.0);
  ce_vs_x_.assign(nx_, 0.0);
  z_centers_.assign(nz_, 0.0);
  x_centers_.assign(nx_, 0.0);
  std::vector<long> cnt_z(nz_, 0), cnt_x(nx_, 0);
  double ce_sum = 0.0;
  for (int iz = 0; iz < nz_; ++iz) {
    z_centers_[iz] = (iz + 0.5) * sz / nz_;
    for (int iy = 0; iy < ny_; ++iy) {
      for (int ix = 0; ix < nx_; ++ix) {
        double ce = cells_[index(ix, iy, iz)].ce;
        ce_vs_z_[iz] += ce;
        cnt_z[iz] += 1;
        ce_vs_x_[ix] += ce;
        cnt_x[ix] += 1;
        ce_sum += ce;
      }
    }
  }
  for (int ix = 0; ix < nx_; ++ix) x_centers_[ix] = -sx / 2.0 + (ix + 0.5) * sx / nx_;
  for (int iz = 0; iz < nz_; ++iz) ce_vs_z_[iz] /= cnt_z[iz];
  for (int ix = 0; ix < nx_; ++ix) ce_vs_x_[ix] /= cnt_x[ix];
  mean_ce_ = cells_.empty() ? 0.0 : ce_sum / cells_.size();
  return true;
}

OpticsCell OpticsMap::response(double x, double y, double z) const {
  const double sx = cfg_.geom.size_x_mm;
  const double sy = cfg_.geom.size_y_mm;
  const double sz = cfg_.geom.size_z_mm;
  double fx = (x + sx / 2.0) / (sx / nx_) - 0.5;
  double fy = (y + sy / 2.0) / (sy / ny_) - 0.5;
  double fz = z / (sz / nz_) - 0.5;
  fx = clampd(fx, 0.0, nx_ - 1.0);
  fy = clampd(fy, 0.0, ny_ - 1.0);
  fz = clampd(fz, 0.0, nz_ - 1.0);
  int i0 = static_cast<int>(fx), j0 = static_cast<int>(fy), k0 = static_cast<int>(fz);
  int i1 = std::min(i0 + 1, nx_ - 1), j1 = std::min(j0 + 1, ny_ - 1),
      k1 = std::min(k0 + 1, nz_ - 1);
  double tx = fx - i0, ty = fy - j0, tz = fz - k0;
  OpticsCell out;
  for (int c = 0; c < 65; ++c) {
    double v000 = cells_[index(i0, j0, k0)].pix_prob[c];
    double v100 = cells_[index(i1, j0, k0)].pix_prob[c];
    double v010 = cells_[index(i0, j1, k0)].pix_prob[c];
    double v110 = cells_[index(i1, j1, k0)].pix_prob[c];
    double v001 = cells_[index(i0, j0, k1)].pix_prob[c];
    double v101 = cells_[index(i1, j0, k1)].pix_prob[c];
    double v011 = cells_[index(i0, j1, k1)].pix_prob[c];
    double v111 = cells_[index(i1, j1, k1)].pix_prob[c];
    double vxy0 = (1 - tx) * ((1 - ty) * v000 + ty * v010) + tx * ((1 - ty) * v100 + ty * v110);
    double vxy1 = (1 - tx) * ((1 - ty) * v001 + ty * v011) + tx * ((1 - ty) * v101 + ty * v111);
    out.pix_prob[c] = (1 - tz) * vxy0 + tz * vxy1;
  }
  double ce000 = cells_[index(i0, j0, k0)].ce, ce100 = cells_[index(i1, j0, k0)].ce,
         ce010 = cells_[index(i0, j1, k0)].ce, ce110 = cells_[index(i1, j1, k0)].ce,
         ce001 = cells_[index(i0, j0, k1)].ce, ce101 = cells_[index(i1, j0, k1)].ce,
         ce011 = cells_[index(i0, j1, k1)].ce, ce111 = cells_[index(i1, j1, k1)].ce;
  double cxy0 = (1 - tx) * ((1 - ty) * ce000 + ty * ce010) + tx * ((1 - ty) * ce100 + ty * ce110);
  double cxy1 = (1 - tx) * ((1 - ty) * ce001 + ty * ce011) + tx * ((1 - ty) * ce101 + ty * ce111);
  out.ce = (1 - tz) * cxy0 + tz * cxy1;
  return out;
}

const OpticsCell& OpticsMap::cell_at(double x, double y, double z) const {
  const double sx = cfg_.geom.size_x_mm;
  const double sy = cfg_.geom.size_y_mm;
  const double sz = cfg_.geom.size_z_mm;
  int ix = static_cast<int>((x + sx / 2.0) / sx * nx_);
  int iy = static_cast<int>((y + sy / 2.0) / sy * ny_);
  int iz = static_cast<int>(z / sz * nz_);
  ix = std::max(0, std::min(nx_ - 1, ix));
  iy = std::max(0, std::min(ny_ - 1, iy));
  iz = std::max(0, std::min(nz_ - 1, iz));
  return cells_[index(ix, iy, iz)];
}

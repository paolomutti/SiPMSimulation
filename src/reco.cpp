#include "reco.h"

#include <cmath>

Reconstructor::Reconstructor(const Config& cfg)
    : pitch_mm_(cfg.sipm.pitch_mm),
      half_span_mm_(cfg.sipm.n_pixels * cfg.sipm.pitch_mm / 2.0),
      half_x_mm_(cfg.geom.size_x_mm / 2.0),
      half_y_mm_(cfg.geom.size_y_mm / 2.0),
      pde_(cfg.sipm.pde),
      adc_scale_(static_cast<double>((1 << cfg.fers.adc_bits) - 1)),
      z_scale_(cfg.geom.size_z_mm) {}

void Reconstructor::pixel_center(int channel, double& x_mm, double& y_mm) const {
  int i = channel % 8;
  int j = channel / 8;
  x_mm = (i + 0.5) * pitch_mm_ - half_span_mm_;
  y_mm = (j + 0.5) * pitch_mm_ - half_span_mm_;
}

bool Reconstructor::centroid(const std::array<double, 64>& weights, double& x_mm,
                             double& y_mm) const {
  double sw = 0.0, sx = 0.0, sy = 0.0;
  for (int p = 0; p < 64; ++p) {
    if (weights[p] <= 0.0) continue;
    double px, py;
    pixel_center(p, px, py);
    sw += weights[p];
    sx += weights[p] * px;
    sy += weights[p] * py;
  }
  if (sw <= 0.0) return false;
  x_mm = sx / sw;
  y_mm = sy / sw;
  return true;
}

bool Reconstructor::ml_position(const std::array<double, 64>& phe, double n_ph, double z_mm,
                                double x0, double y0, double& x_mm, double& y_mm) const {
  if (!map_ || map_->empty()) return false;
  auto logl = [&](double x, double y) {
    OpticsCell c = map_->response(x, y, z_mm);
    double base = n_ph * pde_ * c.ce;
    if (base <= 0.0) return -1e300;
    double ll = 0.0;
    for (int p = 0; p < 64; ++p) {
      double mu = base * c.pix_prob[p];
      if (mu <= 0.0) continue;
      ll += phe[p] * std::log(mu) - mu;
    }
    return ll;
  };
  const double spans[3] = {1.6, 0.4, 0.1};
  const double steps[3] = {0.4, 0.1, 0.025};
  double cx = x0, cy = y0;
  for (int s = 0; s < 3; ++s) {
    double best = -1e300;
    double bx = cx, by = cy;
    int R = static_cast<int>(std::lround(spans[s] / steps[s]));
    for (int i = -R; i <= R; ++i) {
      for (int j = -R; j <= R; ++j) {
        double x = cx + i * steps[s];
        double y = cy + j * steps[s];
        if (x < -half_x_mm_ || x > half_x_mm_ || y < -half_y_mm_ || y > half_y_mm_) continue;
        double ll = logl(x, y);
        if (ll > best) {
          best = ll;
          bx = x;
          by = y;
        }
      }
    }
    cx = bx;
    cy = by;
  }
  x_mm = cx;
  y_mm = cy;
  return true;
}

bool Reconstructor::load_nn(const std::string& path) {
  return nn_.load(path, adc_scale_, static_cast<double>((1 << 9) - 1), z_scale_);
}

bool Reconstructor::nn_position(const std::array<double, 64>& adc_channel,
                                const std::array<double, 64>& tot_channel, double z_mm,
                                double& x_mm, double& y_mm) const {
  if (!nn_.ready()) return false;
  std::array<double, 129> in{};
  for (int c = 0; c < 64; ++c) {
    in[c] = adc_channel[c];
    in[64 + c] = tot_channel[c];
  }
  in[128] = z_mm;
  nn_.forward(in, x_mm, y_mm);
  return true;
}

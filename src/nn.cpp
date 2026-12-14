#include "nn.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <sstream>

bool NnReco::load(const std::string& path, double adc_scale, double tot_scale, double z_scale) {
  ready_ = false;
  std::ifstream f(path);
  if (!f) return false;
  int in_dim = 0, hidden = 0, out_dim = 0;
  f >> in_dim >> hidden >> out_dim;
  if (!f || (in_dim != 64 && in_dim != 128 && in_dim != 129) || out_dim != 2 || hidden <= 0)
    return false;
  w1_.assign(static_cast<size_t>(hidden) * in_dim, 0.0);
  b1_.assign(hidden, 0.0);
  w2_.assign(static_cast<size_t>(2) * hidden, 0.0);
  b2_.assign(2, 0.0);
  for (auto& v : w1_) f >> v;
  for (auto& v : b1_) f >> v;
  for (auto& v : w2_) f >> v;
  for (auto& v : b2_) f >> v;
  if (!f) return false;
  in_dim_ = in_dim;
  hidden_ = hidden;
  adc_scale_ = adc_scale > 0.0 ? adc_scale : 1.0;
  tot_scale_ = tot_scale > 0.0 ? tot_scale : 1.0;
  z_scale_ = z_scale > 0.0 ? z_scale : 1.0;
  ready_ = true;
  return true;
}

void NnReco::forward(const std::array<double, 129>& in, double& x_mm, double& y_mm) const {
  if (!ready_) {
    x_mm = std::numeric_limits<double>::quiet_NaN();
    y_mm = std::numeric_limits<double>::quiet_NaN();
    return;
  }
  std::vector<double> h(hidden_, 0.0);
  for (int j = 0; j < hidden_; ++j) {
    double s = b1_[j];
    for (int i = 0; i < in_dim_; ++i) {
      double scale = (i < 64) ? adc_scale_ : (i < 128 ? tot_scale_ : z_scale_);
      s += w1_[static_cast<size_t>(j) * in_dim_ + i] * (in[i] / scale);
    }
    h[j] = s > 0.0 ? s : 0.0;
  }
  double ox = b2_[0], oy = b2_[1];
  for (int j = 0; j < hidden_; ++j) {
    ox += w2_[j] * h[j];
    oy += w2_[static_cast<size_t>(hidden_) + j] * h[j];
  }
  x_mm = ox;
  y_mm = oy;
}

bool NnReco::train_mlp(const std::string& data_path, const std::string& out_path, int hidden,
                       int epochs, uint64_t seed, double z_scale) {
  std::ifstream in(data_path);
  if (!in) {
    std::cerr << "nn-fit: cannot open " << data_path << "\n";
    return false;
  }
  std::vector<std::vector<double>> X;
  std::vector<std::array<double, 2>> Y;
  int in_dim = 0;
  std::string line;
  while (std::getline(in, line)) {
    if (line.empty() || line[0] == '#') continue;
    std::istringstream ss(line);
    std::array<double, 2> y{};
    if (!(ss >> y[0] >> y[1])) continue;
    std::vector<double> raw;
    double v = 0.0;
    while (ss >> v) raw.push_back(v);
    if (raw.size() != 64 && raw.size() != 128 && raw.size() != 129) continue;
    std::vector<double> x;
    if (raw.size() == 129) {
      // line = x y true_z adc0..63 tot0..63: move z to the last input, scaled by z_scale
      double z = raw[0] / z_scale;
      x.assign(raw.begin() + 1, raw.end());
      for (int i = 0; i < 128; ++i) x[i] /= (i < 64) ? 8191.0 : 511.0;
      x.push_back(z);
    } else {
      x = std::move(raw);
      for (size_t i = 0; i < x.size(); ++i) x[i] /= (i < 64) ? 8191.0 : 511.0;
    }
    if (in_dim == 0) in_dim = static_cast<int>(x.size());
    if (static_cast<int>(x.size()) != in_dim) continue;
    X.push_back(std::move(x));
    Y.push_back(y);
  }
  const size_t n = X.size();
  if (n < 1000 || in_dim == 0) {
    std::cerr << "nn-fit: too few training events: " << n << "\n";
    return false;
  }
  std::cout << "nn-fit: " << n << " events, in_dim=" << in_dim << ", hidden=" << hidden
            << ", epochs=" << epochs << "\n";

  std::mt19937_64 rng(seed);
  std::normal_distribution<double> gauss(0.0, 1.0);
  std::vector<double> W1(static_cast<size_t>(hidden) * in_dim), b1(hidden, 0.0),
      W2(static_cast<size_t>(2) * hidden), b2(2, 0.0);
  for (auto& v : W1) v = gauss(rng) * std::sqrt(2.0 / in_dim);
  for (auto& v : W2) v = gauss(rng) * std::sqrt(2.0 / hidden);

  std::vector<size_t> idx(n);
  for (size_t i = 0; i < n; ++i) idx[i] = i;
  const size_t ntr = n * 9 / 10;

  std::vector<double> mW1(W1.size(), 0.0), vW1(W1.size(), 0.0), mb1(b1.size(), 0.0),
      vb1(b1.size(), 0.0), mW2(W2.size(), 0.0), vW2(W2.size(), 0.0), mb2(2, 0.0), vb2(2, 0.0);
  const double lr = 1e-3, beta1 = 0.9, beta2 = 0.999, eps = 1e-8;
  const size_t batch = 256;
  long step = 0;
  std::vector<double> h(hidden), gh(hidden);

  for (int epoch = 0; epoch < epochs; ++epoch) {
    std::shuffle(idx.begin(), idx.end(), rng);
    double loss = 0.0;
    for (size_t b = 0; b < ntr; b += batch) {
      const size_t bsz = std::min(batch, ntr - b);
      std::vector<double> gW1(W1.size(), 0.0), gb1(b1.size(), 0.0), gW2(W2.size(), 0.0),
          gb2(2, 0.0);
      for (size_t s = 0; s < bsz; ++s) {
        const auto& x = X[idx[b + s]];
        const auto& y = Y[idx[b + s]];
        for (int j = 0; j < hidden; ++j) {
          double acc = b1[j];
          for (int i = 0; i < in_dim; ++i)
            acc += W1[static_cast<size_t>(j) * in_dim + i] * x[i];
          h[j] = acc > 0.0 ? acc : 0.0;
        }
        double ox = b2[0], oy = b2[1];
        for (int j = 0; j < hidden; ++j) {
          ox += W2[j] * h[j];
          oy += W2[static_cast<size_t>(hidden) + j] * h[j];
        }
        double gx = 2.0 * (ox - y[0]) / bsz;
        double gy = 2.0 * (oy - y[1]) / bsz;
        loss += (ox - y[0]) * (ox - y[0]) + (oy - y[1]) * (oy - y[1]);
        gb2[0] += gx;
        gb2[1] += gy;
        for (int j = 0; j < hidden; ++j) {
          gW2[j] += gx * h[j];
          gW2[static_cast<size_t>(hidden) + j] += gy * h[j];
          gh[j] = (h[j] > 0.0) ? (gx * W2[j] + gy * W2[static_cast<size_t>(hidden) + j]) : 0.0;
        }
        for (int j = 0; j < hidden; ++j) {
          gb1[j] += gh[j];
          for (int i = 0; i < in_dim; ++i)
            gW1[static_cast<size_t>(j) * in_dim + i] += gh[j] * x[i];
        }
      }
      ++step;
      auto adam = [&](std::vector<double>& p, std::vector<double>& g, std::vector<double>& m,
                      std::vector<double>& v) {
        for (size_t i = 0; i < p.size(); ++i) {
          m[i] = beta1 * m[i] + (1 - beta1) * g[i];
          v[i] = beta2 * v[i] + (1 - beta2) * g[i] * g[i];
          double mh = m[i] / (1 - std::pow(beta1, step));
          double vh = v[i] / (1 - std::pow(beta2, step));
          p[i] -= lr * mh / (std::sqrt(vh) + eps);
        }
      };
      adam(W1, gW1, mW1, vW1);
      adam(b1, gb1, mb1, vb1);
      adam(W2, gW2, mW2, vW2);
      adam(b2, gb2, mb2, vb2);
    }
    if (epoch % std::max(1, epochs / 10) == 0 || epoch == epochs - 1) {
      double se = 0.0;
      size_t nv = 0;
      for (size_t i = ntr; i < n; ++i) {
        const auto& x = X[idx[i]];
        const auto& y = Y[idx[i]];
        for (int j = 0; j < hidden; ++j) {
          double acc = b1[j];
          for (int k = 0; k < in_dim; ++k) acc += W1[static_cast<size_t>(j) * in_dim + k] * x[k];
          h[j] = acc > 0.0 ? acc : 0.0;
        }
        double ox = b2[0], oy = b2[1];
        for (int j = 0; j < hidden; ++j) {
          ox += W2[j] * h[j];
          oy += W2[static_cast<size_t>(hidden) + j] * h[j];
        }
        se += (ox - y[0]) * (ox - y[0]) + (oy - y[1]) * (oy - y[1]);
        ++nv;
      }
      std::cout << "epoch " << epoch << "  train MSE=" << loss / ntr
                << "  val RMSE=" << std::sqrt(se / (2.0 * nv)) << " mm\n";
    }
  }

  std::ofstream out(out_path);
  if (!out) {
    std::cerr << "nn-fit: cannot write " << out_path << "\n";
    return false;
  }
  out << in_dim << " " << hidden << " 2\n" << std::setprecision(8);
  for (int j = 0; j < hidden; ++j) {
    for (int i = 0; i < in_dim; ++i)
      out << W1[static_cast<size_t>(j) * in_dim + i] << (i + 1 < in_dim ? " " : "\n");
  }
  for (int j = 0; j < hidden; ++j) out << b1[j] << (j + 1 < hidden ? " " : "\n");
  for (int o = 0; o < 2; ++o) {
    for (int j = 0; j < hidden; ++j)
      out << W2[static_cast<size_t>(o) * hidden + j] << (j + 1 < hidden ? " " : "\n");
  }
  out << b2[0] << " " << b2[1] << "\n";
  std::cout << "nn-fit: wrote " << out_path << "\n";
  return true;
}

#include "nn.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <sstream>

static bool train_dense(const std::string& data_path, const std::string& out_path, int hidden,
                        int epochs, uint64_t seed, double z_scale);
static bool train_cnn(const std::string& data_path, const std::string& out_path, int hidden,
                      int epochs, uint64_t seed, double z_scale);

bool NnReco::load(const std::string& path, double adc_scale, double tot_scale, double z_scale) {
  ready_ = false;
  std::ifstream f(path);
  if (!f) return false;
  std::string tok;
  f >> tok;
  int hidden = 0, out_dim = 0;
  bool cnn = !tok.empty() && tok[0] == 'C';
  int in_dim = std::atoi(cnn ? tok.c_str() + 1 : tok.c_str());
  f >> hidden >> out_dim;
  if (!f || (in_dim != 64 && in_dim != 128 && in_dim != 129) || out_dim != 2 || hidden <= 0)
    return false;
  is_cnn_ = cnn;
  if (!cnn) {
    w1_.assign(static_cast<size_t>(hidden) * in_dim, 0.0);
    b1_.assign(hidden, 0.0);
    w2_.assign(static_cast<size_t>(2) * hidden, 0.0);
    b2_.assign(2, 0.0);
    for (auto& v : w1_) f >> v;
    for (auto& v : b1_) f >> v;
    for (auto& v : w2_) f >> v;
    for (auto& v : b2_) f >> v;
  } else {
    const int C = (in_dim == 64) ? 1 : 2;
    const int D = 256 + (in_dim == 129 ? 1 : 0);
    cw1_.assign(8 * C * 9, 0.0);
    cb1_.assign(8, 0.0);
    cw2_.assign(16 * 8 * 9, 0.0);
    cb2_.assign(16, 0.0);
    dw_.assign(static_cast<size_t>(D) * hidden, 0.0);
    db_.assign(hidden, 0.0);
    ow_.assign(static_cast<size_t>(2) * hidden, 0.0);
    ob_.assign(2, 0.0);
    for (auto& v : cw1_) f >> v;
    for (auto& v : cb1_) f >> v;
    for (auto& v : cw2_) f >> v;
    for (auto& v : cb2_) f >> v;
    for (auto& v : dw_) f >> v;
    for (auto& v : db_) f >> v;
    for (auto& v : ow_) f >> v;
    for (auto& v : ob_) f >> v;
  }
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
  if (is_cnn_) {
    const int C = (in_dim_ == 64) ? 1 : 2;
    const bool hasz = (in_dim_ == 129);
    const int D = 256 + (hasz ? 1 : 0);
    double x[2][8][8];
    for (int c = 0; c < C; ++c)
      for (int p = 0; p < 64; ++p)
        x[c][p / 8][p % 8] = in[c * 64 + p] / ((c == 0) ? adc_scale_ : tot_scale_);
    double y1[8][6][6];
    for (int fch = 0; fch < 8; ++fch)
      for (int a = 0; a < 6; ++a)
        for (int b = 0; b < 6; ++b) {
          double acc = cb1_[fch];
          for (int c = 0; c < C; ++c)
            for (int u = 0; u < 3; ++u)
              for (int v = 0; v < 3; ++v)
                acc += cw1_[(fch * C + c) * 9 + u * 3 + v] * x[c][a + u][b + v];
          y1[fch][a][b] = acc > 0.0 ? acc : 0.0;
        }
    double y2[16][4][4];
    for (int g = 0; g < 16; ++g)
      for (int a = 0; a < 4; ++a)
        for (int b = 0; b < 4; ++b) {
          double acc = cb2_[g];
          for (int fch = 0; fch < 8; ++fch)
            for (int u = 0; u < 3; ++u)
              for (int v = 0; v < 3; ++v)
                acc += cw2_[(g * 8 + fch) * 9 + u * 3 + v] * y1[fch][a + u][b + v];
          y2[g][a][b] = acc > 0.0 ? acc : 0.0;
        }
    std::vector<double> hin(D);
    for (int g = 0; g < 16; ++g)
      for (int a = 0; a < 4; ++a)
        for (int b = 0; b < 4; ++b) hin[g * 16 + a * 4 + b] = y2[g][a][b];
    if (hasz) hin[256] = in[128] / z_scale_;
    std::vector<double> h(hidden_, 0.0);
    for (int j = 0; j < hidden_; ++j) {
      double acc = db_[j];
      for (int k = 0; k < D; ++k) acc += dw_[static_cast<size_t>(j) * D + k] * hin[k];
      h[j] = acc > 0.0 ? acc : 0.0;
    }
    x_mm = ob_[0];
    y_mm = ob_[1];
    for (int j = 0; j < hidden_; ++j) {
      x_mm += ow_[j] * h[j];
      y_mm += ow_[static_cast<size_t>(hidden_) + j] * h[j];
    }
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
                       int epochs, uint64_t seed, double z_scale, bool cnn) {
  if (cnn) return train_cnn(data_path, out_path, hidden, epochs, seed, z_scale);
  return train_dense(data_path, out_path, hidden, epochs, seed, z_scale);
}

static bool train_dense(const std::string& data_path, const std::string& out_path, int hidden,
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

static bool train_cnn(const std::string& data_path, const std::string& out_path, int hidden,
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
  const int C = (in_dim == 64) ? 1 : 2;
  const bool hasz = (in_dim == 129);
  const int D = 256 + (hasz ? 1 : 0);
  std::cout << "nn-fit CNN: " << n << " events, in_dim=" << in_dim << ", dense=" << hidden
            << ", epochs=" << epochs << "\n";

  std::mt19937_64 rng(seed);
  std::normal_distribution<double> gauss(0.0, 1.0);
  std::vector<double> CW1(8 * C * 9), CB1(8, 0.0), CW2(16 * 8 * 9), CB2(16, 0.0),
      DW(static_cast<size_t>(D) * hidden), DB(hidden, 0.0), OW(static_cast<size_t>(2) * hidden),
      OB(2, 0.0);
  for (auto& v : CW1) v = gauss(rng) * std::sqrt(2.0 / (C * 9));
  for (auto& v : CW2) v = gauss(rng) * std::sqrt(2.0 / (8 * 9));
  for (auto& v : DW) v = gauss(rng) * std::sqrt(2.0 / D);
  for (auto& v : OW) v = gauss(rng) * std::sqrt(2.0 / hidden);

  std::vector<size_t> idx(n);
  for (size_t i = 0; i < n; ++i) idx[i] = i;
  const size_t ntr = n * 9 / 10;

  std::vector<std::vector<double>> P = {CW1, CB1, CW2, CB2, DW, DB, OW, OB};
  std::vector<double> M[8], V[8];
  for (int i = 0; i < 8; ++i) {
    M[i].assign(P[i].size(), 0.0);
    V[i].assign(P[i].size(), 0.0);
  }
  const double lr = 1e-3, beta1 = 0.9, beta2 = 0.999, eps = 1e-8;
  const size_t batch = 64;
  long step = 0;

  double x[2][8][8], y1[8][6][6], y2[16][4][4], hin[257], h[512];
  double gy2[16][4][4], gy1[8][6][6];

  for (int epoch = 0; epoch < epochs; ++epoch) {
    std::shuffle(idx.begin(), idx.end(), rng);
    double loss = 0.0;
    for (size_t b = 0; b < ntr; b += batch) {
      const size_t bsz = std::min(batch, ntr - b);
      std::vector<std::vector<double>> G(8);
      for (int i = 0; i < 8; ++i) G[i].assign(P[i].size(), 0.0);
      for (size_t s = 0; s < bsz; ++s) {
        const auto& xin = X[idx[b + s]];
        const auto& y = Y[idx[b + s]];
        for (int c = 0; c < C; ++c)
          for (int pp = 0; pp < 64; ++pp)
            x[c][pp / 8][pp % 8] = xin[c * 64 + pp];
        if (hasz) hin[256] = xin[128];
        for (int fch = 0; fch < 8; ++fch)
          for (int a = 0; a < 6; ++a)
            for (int bb = 0; bb < 6; ++bb) {
              double acc = CB1[fch];
              for (int c = 0; c < C; ++c)
                for (int u = 0; u < 3; ++u)
                  for (int v = 0; v < 3; ++v)
                    acc += CW1[(fch * C + c) * 9 + u * 3 + v] * x[c][a + u][bb + v];
              y1[fch][a][bb] = acc > 0.0 ? acc : 0.0;
            }
        for (int g = 0; g < 16; ++g)
          for (int a = 0; a < 4; ++a)
            for (int bb = 0; bb < 4; ++bb) {
              double acc = CB2[g];
              for (int fch = 0; fch < 8; ++fch)
                for (int u = 0; u < 3; ++u)
                  for (int v = 0; v < 3; ++v)
                    acc += CW2[(g * 8 + fch) * 9 + u * 3 + v] * y1[fch][a + u][bb + v];
              y2[g][a][bb] = acc > 0.0 ? acc : 0.0;
            }
        for (int g = 0; g < 16; ++g)
          for (int a = 0; a < 4; ++a)
            for (int bb = 0; bb < 4; ++bb) hin[g * 16 + a * 4 + bb] = y2[g][a][bb];
        for (int j = 0; j < hidden; ++j) {
          double acc = DB[j];
          for (int k = 0; k < D; ++k) acc += DW[static_cast<size_t>(j) * D + k] * hin[k];
          h[j] = acc > 0.0 ? acc : 0.0;
        }
        double ox = OB[0], oy = OB[1];
        for (int j = 0; j < hidden; ++j) {
          ox += OW[j] * h[j];
          oy += OW[static_cast<size_t>(hidden) + j] * h[j];
        }
        double gx = 2.0 * (ox - y[0]) / bsz;
        double gy = 2.0 * (oy - y[1]) / bsz;
        loss += (ox - y[0]) * (ox - y[0]) + (oy - y[1]) * (oy - y[1]);
        G[7][0] += gx;
        G[7][1] += gy;
        std::vector<double> gh(hidden);
        for (int j = 0; j < hidden; ++j) {
          G[6][j] += gx * h[j];
          G[6][static_cast<size_t>(hidden) + j] += gy * h[j];
          gh[j] = (h[j] > 0.0) ? (gx * OW[j] + gy * OW[static_cast<size_t>(hidden) + j]) : 0.0;
        }
        std::vector<double> ghin(D, 0.0);
        for (int j = 0; j < hidden; ++j) {
          G[5][j] += gh[j];
          for (int k = 0; k < D; ++k) {
            G[4][static_cast<size_t>(j) * D + k] += gh[j] * hin[k];
            ghin[k] += gh[j] * DW[static_cast<size_t>(j) * D + k];
          }
        }
        for (int g = 0; g < 16; ++g)
          for (int a = 0; a < 4; ++a)
            for (int bb = 0; bb < 4; ++bb) {
              double gg = ghin[g * 16 + a * 4 + bb] * (y2[g][a][bb] > 0.0 ? 1.0 : 0.0);
              gy2[g][a][bb] = gg;
              G[3][g] += gg;
              for (int fch = 0; fch < 8; ++fch)
                for (int u = 0; u < 3; ++u)
                  for (int v = 0; v < 3; ++v)
                    G[2][(g * 8 + fch) * 9 + u * 3 + v] += gg * y1[fch][a + u][bb + v];
            }
        for (int fch = 0; fch < 8; ++fch)
          for (int pp = 0; pp < 6; ++pp)
            for (int qq = 0; qq < 6; ++qq) {
              double acc = 0.0;
              for (int g = 0; g < 16; ++g)
                for (int u = 0; u < 3; ++u)
                  for (int v = 0; v < 3; ++v)
                    if (pp - u >= 0 && pp - u < 4 && qq - v >= 0 && qq - v < 4)
                      acc += CW2[(g * 8 + fch) * 9 + u * 3 + v] * gy2[g][pp - u][qq - v];
              gy1[fch][pp][qq] = acc * (y1[fch][pp][qq] > 0.0 ? 1.0 : 0.0);
            }
        for (int fch = 0; fch < 8; ++fch)
          for (int a = 0; a < 6; ++a)
            for (int bb = 0; bb < 6; ++bb) {
              double g = gy1[fch][a][bb];
              G[1][fch] += g;
              for (int c = 0; c < C; ++c)
                for (int u = 0; u < 3; ++u)
                  for (int v = 0; v < 3; ++v)
                    G[0][(fch * C + c) * 9 + u * 3 + v] += g * x[c][a + u][bb + v];
            }
      }
      ++step;
      for (int i = 0; i < 8; ++i)
        for (size_t k = 0; k < P[i].size(); ++k) {
          M[i][k] = beta1 * M[i][k] + (1 - beta1) * G[i][k];
          V[i][k] = beta2 * V[i][k] + (1 - beta2) * G[i][k] * G[i][k];
          double mh = M[i][k] / (1 - std::pow(beta1, step));
          double vh = V[i][k] / (1 - std::pow(beta2, step));
          P[i][k] -= lr * mh / (std::sqrt(vh) + eps);
        }
      CW1 = P[0]; CB1 = P[1]; CW2 = P[2]; CB2 = P[3]; DW = P[4]; DB = P[5]; OW = P[6]; OB = P[7];
    }
    if (epoch % std::max(1, epochs / 10) == 0 || epoch == epochs - 1) {
      double se = 0.0;
      size_t nv = 0;
      for (size_t i = ntr; i < n; ++i) {
        const auto& xin = X[idx[i]];
        const auto& y = Y[idx[i]];
        for (int c = 0; c < C; ++c)
          for (int pp = 0; pp < 64; ++pp) x[c][pp / 8][pp % 8] = xin[c * 64 + pp];
        if (hasz) hin[256] = xin[128];
        for (int fch = 0; fch < 8; ++fch)
          for (int a = 0; a < 6; ++a)
            for (int bb = 0; bb < 6; ++bb) {
              double acc = CB1[fch];
              for (int c = 0; c < C; ++c)
                for (int u = 0; u < 3; ++u)
                  for (int v = 0; v < 3; ++v)
                    acc += CW1[(fch * C + c) * 9 + u * 3 + v] * x[c][a + u][bb + v];
              y1[fch][a][bb] = acc > 0.0 ? acc : 0.0;
            }
        for (int g = 0; g < 16; ++g)
          for (int a = 0; a < 4; ++a)
            for (int bb = 0; bb < 4; ++bb) {
              double acc = CB2[g];
              for (int fch = 0; fch < 8; ++fch)
                for (int u = 0; u < 3; ++u)
                  for (int v = 0; v < 3; ++v)
                    acc += CW2[(g * 8 + fch) * 9 + u * 3 + v] * y1[fch][a + u][bb + v];
              y2[g][a][bb] = acc > 0.0 ? acc : 0.0;
            }
        for (int g = 0; g < 16; ++g)
          for (int a = 0; a < 4; ++a)
            for (int bb = 0; bb < 4; ++bb) hin[g * 16 + a * 4 + bb] = y2[g][a][bb];
        for (int j = 0; j < hidden; ++j) {
          double acc = DB[j];
          for (int k = 0; k < D; ++k) acc += DW[static_cast<size_t>(j) * D + k] * hin[k];
          h[j] = acc > 0.0 ? acc : 0.0;
        }
        double ox = OB[0], oy = OB[1];
        for (int j = 0; j < hidden; ++j) {
          ox += OW[j] * h[j];
          oy += OW[static_cast<size_t>(hidden) + j] * h[j];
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
  out << "C" << in_dim << " " << hidden << " 2\n" << std::setprecision(8);
  auto wr = [&](const std::vector<double>& w) {
    for (size_t i = 0; i < w.size(); ++i) out << w[i] << (i + 1 < w.size() ? " " : "\n");
  };
  wr(CW1); wr(CB1); wr(CW2); wr(CB2); wr(DW); wr(DB); wr(OW); wr(OB);
  std::cout << "nn-fit: wrote " << out_path << " (CNN)\n";
  return true;
}

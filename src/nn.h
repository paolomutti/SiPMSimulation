#pragma once

#include <array>
#include <cstdint>
#include <string>
#include <vector>

// Position reco nets. Input = 64 ADC channels (A5202 order, 8x8 grid), optionally
// + 64 ToT (128) and + true z (129); see --nn-input. Architectures (--nn-arch):
//   mlp: in_dim -> hidden -> 2            (weights header "<in_dim> <hidden> 2")
//   cnn: conv3x3(C->8) -> conv3x3(8->16) -> flatten(256[+z]) -> dense hidden -> 2
//        (weights header "C<in_dim> <hidden> 2")
class NnReco {
public:
  bool load(const std::string& path, double adc_scale, double tot_scale, double z_scale);
  bool ready() const { return ready_; }
  int in_dim() const { return in_dim_; }
  bool is_cnn() const { return is_cnn_; }
  void forward(const std::array<double, 129>& in, double& x_mm, double& y_mm) const;

  static bool train_mlp(const std::string& data_path, const std::string& out_path, int hidden,
                        int epochs, uint64_t seed, double z_scale, bool cnn);

private:
  bool ready_ = false;
  bool is_cnn_ = false;
  int in_dim_ = 64;
  double adc_scale_ = 8191.0;
  double tot_scale_ = 511.0;
  double z_scale_ = 4.0;
  int hidden_ = 0;
  // MLP weights
  std::vector<double> w1_;
  std::vector<double> b1_;
  std::vector<double> w2_;
  std::vector<double> b2_;
  // CNN weights: conv1 (8 x C x 3 x 3), conv2 (16 x 8 x 3 x 3), dense ((256+z) x hidden), out
  std::vector<double> cw1_, cb1_, cw2_, cb2_, dw_, db_, ow_, ob_;
};

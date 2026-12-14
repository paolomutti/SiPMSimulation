#pragma once

#include <array>
#include <cstdint>
#include <string>
#include <vector>

// MLP position reco: input = 64 ADC channels (A5202 order), optionally + 64 ToT
// values (128 inputs total, selected with --nn-input adctot). Output = (x,y) mm.
class NnReco {
public:
  bool load(const std::string& path, double adc_scale, double tot_scale, double z_scale);
  bool ready() const { return ready_; }
  int in_dim() const { return in_dim_; }
  void forward(const std::array<double, 129>& in, double& x_mm, double& y_mm) const;

  static bool train_mlp(const std::string& data_path, const std::string& out_path, int hidden,
                        int epochs, uint64_t seed, double z_scale);

private:
  bool ready_ = false;
  int in_dim_ = 64;
  double adc_scale_ = 8191.0;
  double tot_scale_ = 511.0;
  double z_scale_ = 4.0;
  int hidden_ = 0;
  std::vector<double> w1_;
  std::vector<double> b1_;
  std::vector<double> w2_;
  std::vector<double> b2_;
};

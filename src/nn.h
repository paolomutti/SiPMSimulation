#pragma once

#include <array>
#include <cstdint>
#include <string>
#include <vector>

class NnReco {
public:
  bool load(const std::string& path, double input_scale);
  bool ready() const { return ready_; }
  void forward(const std::array<double, 64>& adc, double& x_mm, double& y_mm) const;

  static bool train_mlp(const std::string& data_path, const std::string& out_path, int hidden,
                        int epochs, uint64_t seed);

private:
  bool ready_ = false;
  double input_scale_ = 8191.0;
  int hidden_ = 0;
  std::vector<double> w1_;
  std::vector<double> b1_;
  std::vector<double> w2_;
  std::vector<double> b2_;
};

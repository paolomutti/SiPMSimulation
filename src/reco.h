#pragma once

#include <array>
#include <limits>
#include <string>

#include "config.h"
#include "nn.h"
#include "optics.h"

struct RecoEvent {
  double true_x = 0.0;
  double true_y = 0.0;
  double true_z = 0.0;
  double pha_x = std::numeric_limits<double>::quiet_NaN();
  double pha_y = std::numeric_limits<double>::quiet_NaN();
  double tot_x = std::numeric_limits<double>::quiet_NaN();
  double tot_y = std::numeric_limits<double>::quiet_NaN();
  double ml_x = std::numeric_limits<double>::quiet_NaN();
  double ml_y = std::numeric_limits<double>::quiet_NaN();
  double nn_x = std::numeric_limits<double>::quiet_NaN();
  double nn_y = std::numeric_limits<double>::quiet_NaN();
};

class Reconstructor {
public:
  explicit Reconstructor(const Config& cfg);

  void attach_map(const OpticsMap* map) { map_ = map; }

  void pixel_center(int channel, double& x_mm, double& y_mm) const;

  bool centroid(const std::array<double, 64>& weights, double& x_mm, double& y_mm) const;

  bool ml_position(const std::array<double, 64>& phe, double n_ph, double z_mm, double x0,
                   double y0, double& x_mm, double& y_mm) const;

  bool load_nn(const std::string& path);
  bool nn_position(const std::array<double, 64>& adc_channel,
                   const std::array<double, 64>& tot_channel, double z_mm, double& x_mm,
                   double& y_mm) const;

private:
  double pitch_mm_;
  double half_span_mm_;
  double half_x_mm_;
  double half_y_mm_;
  double pde_;
  double adc_scale_;
  double z_scale_;
  const OpticsMap* map_ = nullptr;
  NnReco nn_;
};

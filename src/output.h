#pragma once

#include <string>

#include "config.h"
#include "material.h"
#include "optics.h"
#include "simulation.h"

namespace output {

void ensure_dirs(const std::string& dir);
void write_run_info(const std::string& dir, const Config& cfg, const Gs20Material& mat,
                    const OpticsMap& map, const FersA5202& fers, const SimResults& res);
void write_events(const std::string& dir, const SimResults& res);
void write_depth_hist(const std::string& dir, const SimResults& res);
void write_depth_model(const std::string& dir, const Config& cfg, const Gs20Material& mat,
                       const SimResults& res);
void write_total_phe_hist(const std::string& dir, const SimResults& res);
void write_total_adc_hist(const std::string& dir, const SimResults& res);
void write_pixel_mean(const std::string& dir, const SimResults& res);
void write_pixel_adc_mean(const std::string& dir, const SimResults& res);
void write_pixel_maps_phys(const std::string& dir, const Config& cfg, const SimResults& res);
void write_pixel_hist(const std::string& dir, const SimResults& res);
void write_pixel_adc_hist(const std::string& dir, const SimResults& res);
void write_pixel_tot_hist(const std::string& dir, const SimResults& res);
void write_ce_profiles(const std::string& dir, const OpticsMap& map);

void write_reco_events(const std::string& dir, const SimResults& res);
void write_reco_diff(const std::string& dir, const Config& cfg, const SimResults& res);
void write_nn_train(const std::string& dir, const Config& cfg, const SimResults& res);
void write_gamma_hist(const std::string& dir, const SimResults& res);
void write_live_frame(const std::string& dir, const Config& cfg, long event, double x_mm,
                      double y_mm, const std::array<long, 65>& n_pix,
                      const std::array<long, 64>& adc_pix);

}  // namespace output

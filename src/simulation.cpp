#include "simulation.h"

#include "neutron.h"
#include "scintillation.h"

Simulation::Simulation(const Config& cfg, Rng& rng, const Gs20Material& mat,
                       const SipmArray& sipm, const OpticsMap& map, const FersA5202& fers)
    : cfg_(cfg), rng_(rng), mat_(mat), sipm_(sipm), map_(map), fers_(fers) {}

SimResults Simulation::run() {
  SimResults res;
  res.events.reserve(static_cast<size_t>(cfg_.run.events));

  NeutronSource source(cfg_, mat_, rng_);
  Scintillation scint(cfg_);
  const bool led = cfg_.src.mode == "led";

  int depth_bins = static_cast<int>(cfg_.geom.size_z_mm / res.depth_bin_mm) + 1;
  res.depth_hist.assign(depth_bins, 0);
  int tot_bins = 1 << cfg_.fers.tot_bits;
  for (auto& h : res.pixel_tot_hist) h.assign(tot_bins, 0);

  for (long e = 0; e < cfg_.run.events; ++e) {
    double x = 0.0, y = 0.0, z = 0.0;
    long n_ph = 0;
    std::array<long, 65> n_pix{};

    if (led) {
      n_ph = rng_.poisson(cfg_.src.led_mean_photons);
      n_pix[cfg_.src.led_pixel] = n_ph;
      ++res.n_events;
      ++res.n_captured;
    } else {
      NeutronTrack tr = source.next();
      ++res.n_events;
      if (!tr.captured) {
        ++res.n_transmitted;
        continue;
      }
      ++res.n_captured;
      x = tr.x_mm;
      y = tr.y_mm;
      z = tr.z_mm;
      n_ph = scint.sample_photons(rng_, cfg_.reaction.q_value_MeV);

      const OpticsCell& cell = map_.cell_at(x, y, z);
      long n_reach = rng_.binomial(n_ph, cell.ce);
      long remaining = n_reach;
      for (int k = 0; k < 65; ++k) {
        double s = cell.suffix[k];
        if (s <= 0.0 || remaining <= 0) continue;
        long nk = rng_.binomial(remaining, cell.pix_prob[k] / s);
        n_pix[k] = nk;
        remaining -= nk;
      }
    }

    long total = 0;
    long total_adc = 0;
    long tot_max_ev = 0;
    for (int k = 0; k < 64; ++k) {
      if (n_pix[k] == 0) continue;
      long phe = sipm_.detect(rng_, n_pix[k]);
      total += phe;
      if (static_cast<long>(res.pixel_hist[k].size()) <= phe) {
        res.pixel_hist[k].resize(static_cast<size_t>(phe) + 1, 0);
      }
      ++res.pixel_hist[k][phe];
      res.pixel_sum[k] += phe;

      long adc = fers_.apply_zs(fers_.phe_to_adc(rng_, phe));
      total_adc += adc;
      if (static_cast<long>(res.pixel_adc_hist[k].size()) <= adc) {
        res.pixel_adc_hist[k].resize(static_cast<size_t>(adc) + 1, 0);
      }
      ++res.pixel_adc_hist[k][adc];
      res.pixel_adc_sum[k] += adc;

      long tot = fers_.tot_counts(adc);
      ++res.pixel_tot_hist[k][tot];
      res.pixel_tot_sum[k] += tot;
      if (tot > tot_max_ev) tot_max_ev = tot;
    }
    if (static_cast<long>(res.total_phe_hist.size()) <= total) {
      res.total_phe_hist.resize(static_cast<size_t>(total) + 1, 0);
    }
    ++res.total_phe_hist[total];
    if (static_cast<long>(res.total_adc_hist.size()) <= total_adc) {
      res.total_adc_hist.resize(static_cast<size_t>(total_adc) + 1, 0);
    }
    ++res.total_adc_hist[total_adc];

    if (!led) {
      int zb = static_cast<int>(z / res.depth_bin_mm);
      if (zb >= depth_bins) zb = depth_bins - 1;
      ++res.depth_hist[zb];
    }

    long n_reach = 0;
    for (int k = 0; k < 64; ++k) n_reach += n_pix[k];
    res.events.push_back({static_cast<double>(e), x, y, z,
                          static_cast<double>(n_ph), static_cast<double>(n_reach),
                          static_cast<double>(total), static_cast<double>(total_adc),
                          static_cast<double>(tot_max_ev)});
  }
  return res;
}

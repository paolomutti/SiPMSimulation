#include "simulation.h"

#include "gamma.h"

#include <iostream>

#include "neutron.h"
#include "scintillation.h"

Simulation::Simulation(const Config& cfg, Rng& rng, const Gs20Material& mat,
                       const SipmArray& sipm, const OpticsMap& map, const FersA5202& fers)
    : cfg_(cfg), rng_(rng), mat_(mat), sipm_(sipm), map_(map), fers_(fers), reco_(cfg) {}

SimResults Simulation::run(const std::function<void(long, double, double,
                                                    const std::array<long, 65>&,
                                                    const std::array<long, 64>&)>& live_cb) {
  SimResults res;
  res.events.reserve(static_cast<size_t>(cfg_.run.events));

  NeutronSource source(cfg_, mat_, rng_);
  Scintillation scint(cfg_);
  const bool led = cfg_.src.mode == "led";
  if (!led) {
    reco_.attach_map(&map_);
    if (reco_.load_nn(cfg_.nn.weights))
      std::cout << "NN reco loaded from " << cfg_.nn.weights << "\n";
  }

  int depth_bins = static_cast<int>(cfg_.geom.size_z_mm / res.depth_bin_mm) + 1;
  res.depth_hist.assign(depth_bins, 0);
  int tot_bins = 1 << cfg_.fers.tot_bits;
  for (auto& h : res.pixel_tot_hist) h.assign(tot_bins, 0);
  res.gamma_dep_hist.assign(200, 0);  // 0.05 MeV bins to 10 MeV
  GammaSource gammas(cfg_, rng_);

  for (long e = 0; e < cfg_.run.events; ++e) {
    double x = 0.0, y = 0.0, z = 0.0;
    long n_ph = 0;
    std::array<long, 65> n_pix{};

    if (led) {
      n_ph = rng_.poisson(cfg_.src.led_mean_photons);
      n_pix[sipm_.pixel_of_channel(cfg_.src.led_pixel)] = n_ph;
      ++res.n_events;
      ++res.n_captured;
    } else {
      NeutronTrack tr = source.next();
      ++res.n_events;
      if (!tr.through_hole) {
        ++res.n_absorbed;
        continue;
      }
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

    for (long g = 0; g < cfg_.gamma.per_event; ++g) {
      GammaHit gh = gammas.next();
      ++res.gamma_n;
      int bin = static_cast<int>(gh.dep_eV / 1e6 / 0.05);
      if (bin >= 0 && bin < 200) ++res.gamma_dep_hist[bin];
      if (gh.channel == -2) {
        ++res.gamma_escaped;
        continue;
      }
      if (gh.channel == -1) {
        ++res.gamma_direct;
        int p = sipm_.pixel_of(gh.x_mm, gh.y_mm);
        if (p < 0) continue;
        long phe = std::lround(gh.dep_eV / 3.6 * cfg_.gamma.si_detect_eff);
        if (phe > 0) n_pix[p] += phe;
        continue;
      }
      ++res.gamma_gs20;
      long n_ph = std::lround(gh.dep_eV / 1e6 * cfg_.gamma.gs20_light_per_MeV);
      if (n_ph <= 0) continue;
      const OpticsCell& cell = map_.cell_at(gh.x_mm, gh.y_mm, gh.z_mm);
      long n_reach = rng_.binomial(n_ph, cell.ce);
      long remaining = n_reach;
      for (int k = 0; k < 65; ++k) {
        double s = cell.suffix[k];
        if (s <= 0.0 || remaining <= 0) continue;
        long nk = rng_.binomial(remaining, cell.pix_prob[k] / s);
        n_pix[k] += nk;
        remaining -= nk;
      }
    }

    long total = 0;
    long total_adc = 0;
    long tot_max_ev = 0;
    std::array<double, 64> w_pha{};
    std::array<double, 64> w_tot{};
    std::array<double, 64> w_phe{};
    std::array<long, 64> adc_pix{};
    std::array<double, 64> w_adc_ch{};
    std::array<double, 64> w_tot_ch{};
    for (int k = 0; k < 64; ++k) {
      if (n_pix[k] == 0) continue;
      int ch = sipm_.channel_of(k);
      long phe = sipm_.detect(rng_, n_pix[k]);
      w_phe[k] = static_cast<double>(phe);
      total += phe;
      if (static_cast<long>(res.pixel_hist[ch].size()) <= phe) {
        res.pixel_hist[ch].resize(static_cast<size_t>(phe) + 1, 0);
      }
      ++res.pixel_hist[ch][phe];
      res.pixel_sum[ch] += phe;

      long adc = fers_.apply_zs(fers_.phe_to_adc(rng_, phe));
      total_adc += adc;
      if (static_cast<long>(res.pixel_adc_hist[ch].size()) <= adc) {
        res.pixel_adc_hist[ch].resize(static_cast<size_t>(adc) + 1, 0);
      }
      ++res.pixel_adc_hist[ch][adc];
      res.pixel_adc_sum[ch] += adc;

      long tot = fers_.tot_counts(adc);
      ++res.pixel_tot_hist[ch][tot];
      res.pixel_tot_sum[ch] += tot;
      if (tot > tot_max_ev) tot_max_ev = tot;

      w_pha[k] = (adc >= cfg_.fers.threshold_adc) ? static_cast<double>(adc) : 0.0;
      w_tot[k] = static_cast<double>(tot);
      adc_pix[k] = adc;
      w_adc_ch[ch] = static_cast<double>(adc);
      w_tot_ch[ch] = static_cast<double>(tot);
    }
    if (!led && live_cb) live_cb(e, x, y, n_pix, adc_pix);
    if (!led) {
      RecoEvent re;
      re.true_x = x;
      re.true_y = y;
      re.true_z = z;
      double rx = 0.0, ry = 0.0;
      if (reco_.centroid(w_pha, rx, ry)) {
        re.pha_x = rx;
        re.pha_y = ry;
        reco_.ml_position(w_phe, static_cast<double>(n_ph), z, rx, ry, re.ml_x, re.ml_y);
      }
      if (reco_.centroid(w_tot, rx, ry)) {
        re.tot_x = rx;
        re.tot_y = ry;
      }
      reco_.nn_position(w_adc_ch, w_tot_ch, z, re.nn_x, re.nn_y);
      res.reco.push_back(re);
      if (cfg_.nn.train) {
        std::array<long, 128> a{};
        for (int c = 0; c < 64; ++c) {
          a[c] = static_cast<long>(w_adc_ch[c]);
          a[64 + c] = static_cast<long>(w_tot_ch[c]);
        }
        res.nn_adc.push_back(a);
      }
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

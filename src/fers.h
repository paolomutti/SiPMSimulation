#pragma once

#include "config.h"
#include "rng.h"

class FersA5202 {
public:
  explicit FersA5202(const Config& cfg);

  double charge_per_phe_pC() const;
  double preamp_gain_V_per_pC() const;
  int adc_max() const;
  double adc_per_phe() const;
  long phe_to_adc(Rng& rng, long phe) const;
  int tot_max_counts() const;
  long tot_counts(long adc) const;
  long apply_zs(long adc) const;

private:
  Config::Fers cfg_;
  double sipm_gain_;
};

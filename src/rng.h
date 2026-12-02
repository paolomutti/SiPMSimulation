#pragma once

#include <cstdint>
#include <random>

struct Vec3 {
  double x = 0.0, y = 0.0, z = 0.0;
};

class Rng {
public:
  explicit Rng(uint64_t seed);
  double uniform();
  double uniform(double a, double b);
  long poisson(double mean);
  long binomial(long n, double p);
  double gaussian(double sigma);
  Vec3 isotropic();
  Vec3 cosine_hemisphere(const Vec3& n);

private:
  std::mt19937_64 eng_;
};

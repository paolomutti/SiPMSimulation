#pragma once

#include <cstdint>
#include <iosfwd>
#include <string>

struct Config {
  struct Geometry {
    double size_x_mm = 24.0;
    double size_y_mm = 24.0;
    double size_z_mm = 4.0;
  } geom;

  struct Material {
    double density_g_cm3 = 2.50;
    double li_total_cm3 = 1.7e22;
    double li6_enrichment = 0.95;
    double li6_natural_abundance = 0.0759;
    double sigma_li6_thermal_b = 940.0;
    double n_glass = 1.55;
    double attenuation_length_mm = 2000.0;
  } mat;

  struct Neutron {
    double energy_eV = 0.0253;
  } neu;

  struct Reaction {
    double q_value_MeV = 4.783;
  } reaction;

  struct Light {
    double yield_ph_per_MeV = 4000.0;
    double quench_factor = 0.31;
  } light;

  struct Optics {
    double reflectivity = 0.97;
    bool reflector_diffuse = true;
    double n_grease = 1.46;
    double n_sipm = 1.50;
    int grid_x = 10;
    int grid_y = 10;
    int grid_z = 6;
    int photons_per_cell = 3000;
    int max_steps = 2000;
  } opt;

  struct Sipm {
    int n_pixels = 8;
    double pitch_mm = 3.2;
    double active_mm = 3.0;
    double pde = 0.45;
    double vbr_V = 38.0;
    double overvoltage_V = 2.7;
    double gain = 2.5e6;
  } sipm;

  struct Fers {
    double cf_fF = 150.0;
    bool hg = true;
    double shaper_gain = 1.0;
    int adc_bits = 13;
    double adc_fs_V = 2.5;
    double noise_lsb = 0.0;
    double threshold_adc = 44.0;
    bool zero_suppress = true;
    double fast_shaper_ns = 15.0;
    double tot_lsb_ns = 0.5;
    int tot_bits = 9;
  } fers;

  struct Source {
    std::string mode = "neutron";
    double led_mean_photons = 15.7;
    int led_pixel = 36;
  } src;

  struct Run {
    long events = 100000;
    uint64_t seed = 42;
    std::string outdir = "data";
    bool selftest = false;
    bool help = false;
  } run;
};

Config parse_args(int argc, char** argv);
void print_usage(std::ostream& os);
void print_config(std::ostream& os, const Config& cfg);

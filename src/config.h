#pragma once

#include <array>
#include <cstdint>
#include <iosfwd>
#include <string>

struct Config {
  struct Geometry {
    double size_x_mm = 25.6;
    double size_y_mm = 25.6;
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
    double reflectivity = 0.97;        // sets both side and back (kept for compatibility)
    double side_reflectivity = 0.97;   // 4 side walls (x/y)
    double back_reflectivity = 0.97;   // back face z=0 (opposite the SiPM)
    bool reflector_diffuse = true;
    double n_grease = 1.46;
    double n_sipm = 1.50;
    int grid_x = 10;
    int grid_y = 10;
    int grid_z = 6;
    int photons_per_cell = 3000;
    int max_steps = 2000;
    std::string map_in;
    std::string map_out;
  } opt;

  struct Absorber {
    bool enabled = false;
    double hole_diameter_mm = 0.1;
    double hole_x_mm = 0.0;
    double hole_y_mm = 0.0;
  } absorber;

  struct Sipm {
    int n_pixels = 8;
    double pitch_mm = 3.2;
    double active_mm = 3.0;
    double pde = 0.45;
    double vbr_V = 38.0;
    double overvoltage_V = 2.7;
    double gain = 2.5e6;
    std::array<int, 64> panel_map = {
        47, 45, 39, 37, 38, 36, 46, 44,
        55, 53, 63, 61, 62, 60, 54, 52,
        43, 41, 35, 33, 34, 32, 42, 40,
        51, 49, 59, 57, 58, 56, 50, 48,
        10,  8,  2,  0,  3,  1, 11,  9,
        18, 16, 26, 24, 27, 25, 19, 17,
        14, 12,  6,  4,  7,  5, 15, 13,
        22, 20, 30, 28, 31, 29, 23, 21,
    };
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

  struct Reco {
    double diff_range_mm = 3.0;
    double diff_bin_mm = 0.1;
  } reco;

  struct Nn {
    bool train = false;
    std::string weights = "nn_weights.dat";
    std::string data = "nn_train.dat";
    int fit_hidden = 0;
    int fit_epochs = 0;
    std::string input = "adc";
    std::string arch = "mlp";
  } nn;

  struct Live {
    bool enabled = false;
    long events = 100;
    double hz = 2.0;
    std::string outdir = "live";
  } live;

  struct Source {
    std::string mode = "neutron";
    double led_mean_photons = 15.7;
    int led_pixel = 36;
  } src;

  struct Gamma {
    long per_event = 0;           // number of gammas per neutron event (0 = off)
    double e_min_eV = 100.0;     // soft X-ray edge
    double e_max_eV = 10e6;       // 10 MeV
    double spectral_index = 1.0; // dN/dE ~ E^-index (low prob at high E)
    double si_thickness_um = 300.0;
    double si_detect_eff = 0.6;    // e-h pair -> avalanche probability in Si (fill factor)
    double gs20_light_per_MeV = 4000.0;
  } gamma;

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

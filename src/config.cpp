#include "config.h"

#include <ostream>
#include <stdexcept>

Config parse_args(int argc, char** argv) {
  Config c;
  for (int i = 1; i < argc; ++i) {
    std::string a = argv[i];
    auto next = [&](const char* name) -> std::string {
      if (i + 1 >= argc) throw std::runtime_error(std::string("missing value for ") + name);
      return argv[++i];
    };
    if (a == "--events") c.run.events = std::stol(next("--events"));
    else if (a == "--seed") c.run.seed = std::stoull(next("--seed"));
    else if (a == "--out") c.run.outdir = next("--out");
    else if (a == "--energy-eV") c.neu.energy_eV = std::stod(next("--energy-eV"));
    else if (a == "--pde") c.sipm.pde = std::stod(next("--pde"));
    else if (a == "--sipm-gain") c.sipm.gain = std::stod(next("--sipm-gain"));
    else if (a == "--reflectivity") {
      c.opt.reflectivity = std::stod(next("--reflectivity"));
      c.opt.side_reflectivity = c.opt.reflectivity;
      c.opt.back_reflectivity = c.opt.reflectivity;
    }
    else if (a == "--reflectivity-side") c.opt.side_reflectivity = std::stod(next("--reflectivity-side"));
    else if (a == "--reflectivity-back") c.opt.back_reflectivity = std::stod(next("--reflectivity-back"));
    else if (a == "--light-yield") c.light.yield_ph_per_MeV = std::stod(next("--light-yield"));
    else if (a == "--quench") c.light.quench_factor = std::stod(next("--quench"));
    else if (a == "--attenuation-mm") c.mat.attenuation_length_mm = std::stod(next("--attenuation-mm"));
    else if (a == "--photons-per-cell") c.opt.photons_per_cell = std::stoi(next("--photons-per-cell"));
    else if (a == "--cf-fF") c.fers.cf_fF = std::stod(next("--cf-fF"));
    else if (a == "--fers-range") {
      std::string r = next("--fers-range");
      if (r == "HG" || r == "hg") c.fers.hg = true;
      else if (r == "LG" || r == "lg") c.fers.hg = false;
      else throw std::runtime_error("--fers-range must be HG or LG");
    }
    else if (a == "--shaper-gain") c.fers.shaper_gain = std::stod(next("--shaper-gain"));
    else if (a == "--adc-bits") c.fers.adc_bits = std::stoi(next("--adc-bits"));
    else if (a == "--adc-fs") c.fers.adc_fs_V = std::stod(next("--adc-fs"));
    else if (a == "--adc-noise-lsb") c.fers.noise_lsb = std::stod(next("--adc-noise-lsb"));
    else if (a == "--threshold-adc") c.fers.threshold_adc = std::stod(next("--threshold-adc"));
    else if (a == "--zs") c.fers.zero_suppress = std::stoi(next("--zs")) != 0;
    else if (a == "--fast-shaper-ns") c.fers.fast_shaper_ns = std::stod(next("--fast-shaper-ns"));
    else if (a == "--tot-lsb-ns") c.fers.tot_lsb_ns = std::stod(next("--tot-lsb-ns"));
    else if (a == "--tot-bits") c.fers.tot_bits = std::stoi(next("--tot-bits"));
    else if (a == "--map-in") c.opt.map_in = next("--map-in");
    else if (a == "--map-out") c.opt.map_out = next("--map-out");
    else if (a == "--gammas") c.gamma.per_event = std::stol(next("--gammas"));
    else if (a == "--gamma-e-min-eV") c.gamma.e_min_eV = std::stod(next("--gamma-e-min-eV"));
    else if (a == "--gamma-e-max-eV") c.gamma.e_max_eV = std::stod(next("--gamma-e-max-eV"));
    else if (a == "--gamma-index") c.gamma.spectral_index = std::stod(next("--gamma-index"));
    else if (a == "--gamma-si-um") c.gamma.si_thickness_um = std::stod(next("--gamma-si-um"));
    else if (a == "--gamma-si-eff") c.gamma.si_detect_eff = std::stod(next("--gamma-si-eff"));
    else if (a == "--gamma-light") c.gamma.gs20_light_per_MeV = std::stod(next("--gamma-light"));
    else if (a == "--absorber") c.absorber.enabled = true;
    else if (a == "--hole-mm") c.absorber.hole_diameter_mm = std::stod(next("--hole-mm"));
    else if (a == "--hole-x") c.absorber.hole_x_mm = std::stod(next("--hole-x"));
    else if (a == "--hole-y") c.absorber.hole_y_mm = std::stod(next("--hole-y"));
    else if (a == "--mode") {
      std::string m = next("--mode");
      if (m == "neutron" || m == "led") c.src.mode = m;
      else throw std::runtime_error("--mode must be neutron or led");
    }
    else if (a == "--led-mu") c.src.led_mean_photons = std::stod(next("--led-mu"));
    else if (a == "--opt-grid") {
      int g = std::stoi(next("--opt-grid"));
      c.opt.grid_x = g;
      c.opt.grid_y = g;
      c.opt.grid_z = g;
    }
    else if (a == "--photons-per-cell") c.opt.photons_per_cell = std::stoi(next("--photons-per-cell"));
    else if (a == "--reco-range-mm") c.reco.diff_range_mm = std::stod(next("--reco-range-mm"));
    else if (a == "--reco-bin-mm") c.reco.diff_bin_mm = std::stod(next("--reco-bin-mm"));
    else if (a == "--nn-train") c.nn.train = std::stoi(next("--nn-train")) != 0;
    else if (a == "--nn-weights") c.nn.weights = next("--nn-weights");
    else if (a == "--nn-data") c.nn.data = next("--nn-data");
    else if (a == "--nn-arch") {
      std::string m = next("--nn-arch");
      if (m == "mlp" || m == "cnn") c.nn.arch = m;
      else throw std::runtime_error("--nn-arch must be mlp or cnn");
    }
    else if (a == "--nn-input") {
      std::string m = next("--nn-input");
      if (m == "adc" || m == "adctot" || m == "adctotz") c.nn.input = m;
      else throw std::runtime_error("--nn-input must be adc, adctot or adctotz");
    }
    else if (a == "--nn-fit") {
      c.nn.fit_hidden = std::stoi(next("--nn-fit"));
      c.nn.fit_epochs = std::stoi(next("--nn-fit"));
    }
    else if (a == "--live") c.live.enabled = true;
    else if (a == "--live-events") c.live.events = std::stol(next("--live-events"));
    else if (a == "--live-hz") c.live.hz = std::stod(next("--live-hz"));
    else if (a == "--live-out") c.live.outdir = next("--live-out");
    else if (a == "--led-pixel") c.src.led_pixel = std::stoi(next("--led-pixel"));
    else if (a == "--selftest") c.run.selftest = true;
    else if (a == "--help" || a == "-h") c.run.help = true;
    else throw std::runtime_error("unknown argument: " + a);
  }
  return c;
}

void print_usage(std::ostream& os) {
  os << "detector_sim - thermal neutron detector simulation (GS20 + S14161-3050AS-08 + FERS A5202)\n"
        "usage: detector_sim [options]\n"
        "  --events N            number of neutrons to simulate (default 100000)\n"
        "  --seed S              RNG seed (default 42)\n"
        "  --out DIR             output directory (default data)\n"
        "  --energy-eV E         neutron energy in eV (default 0.0253, thermal)\n"
        "  --pde P               SiPM PDE at 395 nm (default 0.45)\n"
        "  --sipm-gain M         SiPM avalanche gain e/phe (default 2.5e6 at Vop=VBR+2.7 V)\n"
        "  --reflectivity R      reflector reflectivity on all 5 non-readout faces (default 0.97)\n"
        "  --reflectivity-side R 4 side walls only (overrides --reflectivity for them)\n"
        "  --reflectivity-back R back face z=0 only (opposite the SiPM)\n"
        "  --light-yield Y       electron-equivalent light yield ph/MeV (default 4000)\n"
        "  --quench Q            quenching factor for the capture products (default 0.31)\n"
        "  --attenuation-mm L    bulk optical attenuation length in mm (default 2000)\n"
        "  --photons-per-cell N  MC photons per optics-map cell (default 3000)\n"
        "  --cf-fF C             A5202 CITIROC feedback cap in fF, 25..1575 (default 150)\n"
        "  --fers-range HG|LG    A5202 preamp range (default HG)\n"
        "  --shaper-gain G       slow shaper peak gain (default 1.0)\n"
        "  --adc-bits B          A5202 PHA ADC bits (default 13)\n"
        "  --adc-fs V            ADC full scale in V (default 2.5)\n"
        "  --adc-noise-lsb S     Gaussian electronics noise in ADC LSB (default 0)\n"
        "  --threshold-adc T     discriminator threshold in ADC counts (default 44 = 1/3 phe HG)\n"
        "  --zs 0|1              zero suppression of ADC below threshold (default 1)\n"
        "  --fast-shaper-ns TAU  CITIROC fast shaper peaking time in ns (default 15)\n"
        "  --tot-lsb-ns L        ToT LSB in ns, internal conversion only (default 0.5)\n"
        "  --tot-bits B          ToT register width in bits (default 9, max 511 LSB)\n"
        "  --mode neutron|led    source mode (default neutron)\n"
        "  --map-out FILE        dump the optics map to FILE after building\n"
        "  --map-in FILE         load the optics map from FILE instead of MC-building it\n"
        "  --gammas N            N gammas per neutron event (gamma background, default 0)\n"
        "  --gamma-e-min-eV E    gamma spectrum low edge in eV (default 100, soft X-ray)\n"
        "  --gamma-e-max-eV E    gamma spectrum high edge in eV (default 10 MeV)\n"
        "  --gamma-index S       spectral index, dN/dE ~ E^-S (default 1; low prob at high E)\n"
        "  --gamma-si-um T       SiPM Si thickness in um for direct detection (default 300)\n"
        "  --gamma-si-eff F      direct-detection efficiency per e-h pair (default 0.6)\n"
        "  --gamma-light L       GS20 light yield in photons/MeV for gammas (default 4000)\n"
        "  --absorber            neutron absorber plate in front of the detector, with one hole\n"
        "  --hole-mm D           hole diameter in mm (default 0.1)\n"
        "  --hole-x X            hole center x in mm (default 0)\n"
        "  --hole-y Y            hole center y in mm (default 0)\n"
        "  --led-mu M            LED mode: mean photons per pulse (default 15.7)\n"
        "  --led-pixel K         LED mode: illuminated A5202 channel 0..63 (default 36)\n"
        "  --opt-grid G          optics-map grid GxGxG cells (default 10x10x6)\n"
        "  --reco-range-mm R     position-reco difference histogram range +/-R mm (default 3)\n"
        "  --reco-bin-mm B       position-reco difference histogram bin in mm (default 0.1)\n"
        "  --nn-train 0|1        export NN training data to <out>/nn_train.dat (default 0)\n"
        "  --nn-weights FILE     MLP weights for NN position reco (default nn_weights.dat)\n"
        "  --nn-data FILE        training data for --nn-fit (default nn_train.dat)\n"
        "  --nn-input adc|adctot|adctotz  NN input: 64 ADC, 128 = ADC+ToT, 129 = ADC+ToT+true z (default adc; z is sim-only)\n"
        "  --nn-fit H EPOCHS     train the net on --nn-data and write --nn-weights, then exit\n"
        "  --nn-arch mlp|cnn     net architecture for --nn-fit (default mlp)\n"
        "  --live                live mode: real-time plot frames, 100 neutrons at 2 Hz\n"
        "  --live-events N       live mode: number of neutrons (default 100)\n"
        "  --live-hz H           live mode: event rate in Hz (default 2)\n"
        "  --live-out DIR        live mode: frame output directory (default live)\n"
        "  --selftest            run analytic checks and exit\n"
        "  --help                this message\n";
}

void print_config(std::ostream& os, const Config& c) {
  os << "geometry: " << c.geom.size_x_mm << " x " << c.geom.size_y_mm << " x "
     << c.geom.size_z_mm << " mm (SiPM on z=" << c.geom.size_z_mm << " face)\n"
     << "material: GS20, rho=" << c.mat.density_g_cm3 << " g/cm3, N_Li="
     << c.mat.li_total_cm3 << " cm-3, Li6 enrichment=" << c.mat.li6_enrichment
     << " (natural " << c.mat.li6_natural_abundance << ")\n"
     << "neutron: E=" << c.neu.energy_eV << " eV, sigma_Li6(0.0253 eV)="
     << c.mat.sigma_li6_thermal_b << " b (1/v below)\n"
     << "reaction: Li6(n,alpha)t, Q=" << c.reaction.q_value_MeV << " MeV\n"
     << "light: " << c.light.yield_ph_per_MeV << " ph/MeV, quench=" << c.light.quench_factor
     << " -> " << c.light.yield_ph_per_MeV * c.light.quench_factor * c.reaction.q_value_MeV
     << " ph per capture\n"
     << "optics: R_side=" << c.opt.side_reflectivity << " R_back=" << c.opt.back_reflectivity
     << (c.opt.reflector_diffuse ? " diffuse" : " specular")
     << ", n_glass=" << c.mat.n_glass << ", n_grease=" << c.opt.n_grease
     << ", n_sipm=" << c.opt.n_sipm << ", attenuation=" << c.mat.attenuation_length_mm << " mm\n"
     << "optics map: " << c.opt.grid_x << "x" << c.opt.grid_y << "x" << c.opt.grid_z
     << " cells, " << c.opt.photons_per_cell << " photons/cell\n"
     << "sipm: S14161-3050AS-08, " << c.sipm.n_pixels << "x" << c.sipm.n_pixels
     << ", pitch=" << c.sipm.pitch_mm << " mm, active=" << c.sipm.active_mm
     << " mm, PDE=" << c.sipm.pde << ", VBR=" << c.sipm.vbr_V << " V, Vop="
     << c.sipm.overvoltage_V << " V, gain=" << c.sipm.gain << " e/phe\n"
     << "fers A5202: range=" << (c.fers.hg ? "HG" : "LG") << ", Cf=" << c.fers.cf_fF
     << " fF, shaper_gain=" << c.fers.shaper_gain << ", ADC=" << c.fers.adc_bits
     << " bit over " << c.fers.adc_fs_V << " V, noise=" << c.fers.noise_lsb << " LSB\n"
     << "fers timing: threshold=" << c.fers.threshold_adc << " ADC (ZS " << (c.fers.zero_suppress ? "on" : "off") << "), fast shaper "
     << c.fers.fast_shaper_ns << " ns, ToT LSB=" << c.fers.tot_lsb_ns << " ns, "
     << c.fers.tot_bits << " bit (max " << ((1 << c.fers.tot_bits) - 1) << " LSB)\n"
     << "gamma: per_event=" << c.gamma.per_event << ", E in [" << c.gamma.e_min_eV << ", "
     << c.gamma.e_max_eV << "] eV, index=" << c.gamma.spectral_index
     << ", Si " << c.gamma.si_thickness_um << " um (eff " << c.gamma.si_detect_eff << ")"
     << ", GS20 light " << c.gamma.gs20_light_per_MeV << " ph/MeV\n"
     << "absorber: " << (c.absorber.enabled ? "ON" : "off")
     << (c.absorber.enabled
             ? ", hole d=" + std::to_string(c.absorber.hole_diameter_mm) + " mm at (" +
                   std::to_string(c.absorber.hole_x_mm) + ", " +
                   std::to_string(c.absorber.hole_y_mm) + ") mm"
             : "")
     << "\n"
     << "reco: CoG of hit pixels, weights = PHA amplitude and ToT, both zeroed below the threshold "
     << c.fers.threshold_adc << " ADC; diff hist +/-"
     << c.reco.diff_range_mm << " mm, bin " << c.reco.diff_bin_mm << " mm\n"
     << "nn: train=" << (c.nn.train ? 1 : 0) << ", weights=" << c.nn.weights
     << ", data=" << c.nn.data << ", input=" << c.nn.input << ", arch=" << c.nn.arch
     << (c.nn.fit_hidden > 0 ? ", fit=" + std::to_string(c.nn.fit_hidden) + "x" +
                                  std::to_string(c.nn.fit_epochs) : "")
     << "\n"
     << "live: " << (c.live.enabled ? "ON" : "off") << ", events=" << c.live.events
     << ", hz=" << c.live.hz << ", out=" << c.live.outdir << "\n"
     << "source: mode=" << c.src.mode
     << (c.src.mode == "led" ? " (pulsed LED, mu=" + std::to_string(c.src.led_mean_photons)
        + " ph/pulse, pixel " + std::to_string(c.src.led_pixel) + ")" : " (thermal neutron beam)")
     << "\n"
     << "run: events=" << c.run.events << ", seed=" << c.run.seed << ", out=" << c.run.outdir << "\n";
}

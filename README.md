# Thermal neutron detector simulation (GS20 + Hamamatsu S14161-3050AS-08 + CAEN FERS A5202)

Monte Carlo simulation of a thermal neutron detector in C++17 (standard library only).
Units: **phe** up to the SiPM, **ADC counts** and **ToT in LSB** after the FERS A5202.

## Detector model

- Scintillator: **GS20 lithium glass**, 25.6 x 25.6 x 4 mm (x, y, thickness z).
  - density 2.50 g/cm3, total Li density 1.7e22 cm-3, **95% Li-6 enriched**
    (natural Li is 7.5% Li-6; both values are kept in the config).
  - Thermal capture: Li-6(n,alpha)t, Q = 4.783 MeV (alpha 2.05 MeV + triton 2.73 MeV,
    fully absorbed in the glass since the ranges are tens of um).
  - Cross section: 940 b at 0.0253 eV with 1/v scaling, used to sample the
    interaction point from an exponential law with mean free path
    lambda = 1/(N_Li6 * sigma). For the defaults: Sigma = 15.2 cm-1,
    lambda = 0.66 mm, capture probability in 4 mm = 99.8%.
  - Light: 4000 ph/MeV electron-equivalent x quenching factor 0.31 for the
    alpha+triton -> ~5900 photons per captured neutron (GS20 thermal peak is
    ~1.6 MeV gamma-equivalent, i.e. ~6000 ph).
- Optics: 5 reflective faces (reflectivity 0.97, diffuse by default) recover the
  light not emitted toward the SiPM; the 6th face (z = 4 mm) is coupled with
  optical grease (n = 1.46) to the SiPM (n = 1.50). Escape through that face uses
  angle-dependent Fresnel transmittance (glass -> grease -> SiPM, with total
  internal reflection). Bulk attenuation length is configurable.
- SiPM: **Hamamatsu S14161-3050AS-08**, 8 x 8 pixels, 3.0 x 3.0 mm active area,
  3.2 mm pitch (0.2 mm dead gap). Photons landing in the gap are lost; on an
  active pixel each photon produces 1 phe with probability PDE = 0.45 (at the
  395 nm emission peak of GS20). SiPM amplification: avalanche gain
  M = 2.5e6 e/phe at Vop = VBR + 2.7 V (VBR = 38 V), so 1 phe = M*e = 0.40 pC.
- Readout: **CAEN FERS A5202** (2 x CITIROC-1A, 64 ch, one per SiPM pixel).
  - Charge path (PHA): preamp gain set by the feedback capacitor Cf
    (25-1575 fF in 25 fF steps): HG = 15 pF/Cf, LG = 1.5 pF/Cf, in mV/pC
    (default Cf = 150 fF -> HG = 100 mV/pC, ~40 mV per phe). Slow shaper
    (12.5-87.5 ns) with peak sensing; peak digitized by the on-board ADC:
    **13 bit** (8191 counts) over the full-scale voltage (default 2.5 V,
    `--adc-fs`; CAEN publishes the 13 bits but not the volts - calibrate with
    the charge injector). Chain:
    ADC = round(phe * M*e * (15 or 1.5 pF/Cf) * G_shaper / V_fs * 8191),
    clipped to [0, 8191]; optional Gaussian noise (`--adc-noise-lsb`).
  - Timing path (ToT): fast shaper (15 ns peaking) + discriminator. The
    threshold is set in **ADC counts** (`--threshold-adc`, default 44 = 1/3 phe
    in HG). The pulse is modeled as a CR-RC^2 shape s(t) = (t/tp)^2 e^{2(1-t/tp)}
    with tp = 15 ns; the two crossings of s(t) = threshold/amplitude give the
    width, converted to **ToT in LSB** (1 LSB = 0.5 ns, `--tot-lsb-ns`) and
    clamped to the **9-bit register: 0..511 LSB** (`--tot-bits`). ToT is stored
    and plotted in LSB, never in time. Channels at/below threshold get ToT = 0.

## LED test mode (multiphoton calibration)

`--mode led` bypasses the scintillator/optics and directly illuminates one
pixel (`--led-pixel`, default 36) with a pulsed LED: n_photons ~ Poisson
(`--led-mu`, default 15.7 ph/pulse), then phe = Binomial(n, PDE) -> ADC -> ToT
as usual. The single-pixel ADC spectrum is written to `<out>/total_adc_hist.dat`
and compared with the measurement in `scripts/plot_led.gp`
(`data/led_measured.dat` is the spectrum extracted from the measured PNG).

Parameters that reproduce the measured HG=58 spectrum (Mean 263.839 ch,
RMS 99.205 ch, gain 37.3 ch/phe):

    ./build/detector_sim --mode led --events 200000 --out data_led \
        --led-mu 15.7 --led-pixel 36 --cf-fF 258.62 --shaper-gain 0.49 \
        --adc-noise-lsb 6
    gnuplot scripts/plot_led.gp

Mapping: HG gain 58 mV/pC -> Cf = 15 pF/58 = 258.6 fF; 1 phe = 0.4005 pC ->
23.2 mV at the preamp; slow-shaper peak gain 0.49 -> 11.4 mV/phe ->
37.3 ADC/phe (13-bit, 2.5 V FS); mu = 15.7 ph/pulse x PDE 0.45 = 7.07 phe/pulse
-> mean 263.8 ch, RMS sqrt(7.07)*37.3 = 99.2 ch (Poisson LED: RMS^2 = mean*gain).

## Layout

    src/
      main.cpp          orchestration, CLI
      config.{h,cpp}    all parameters + command line parsing
      constants.h       physical constants
      rng.{h,cpp}       RNG wrapper (mt19937_64, distributions)
      material.h        GS20: Li-6 number density, cross sections, mean free path
      neutron.{h,cpp}   neutron source + interaction point from Li-6 cross section
      scintillation.h   deposited energy -> photon number (Poisson)
      optics.{h,cpp}    Fresnel coupling, reflectors, photon transport, collection map
      sipm.h            S14161-3050AS-08 geometry, pixel mapping, PDE -> phe
      fers.{h,cpp}      A5202: SiPM gain -> charge -> preamp -> 13-bit ADC; threshold + ToT (LSB)
      simulation.{h,cpp} event loop
      output.{h,cpp}    writers for data/
      selftest.{h,cpp}  analytic checks (--selftest)
    scripts/            gnuplot plotting scripts
    data/               simulation output (created by the run)

## Build and run

    make                # or: cmake -B build && cmake --build build
    ./build/detector_sim --selftest                 # analytic checks
    ./build/detector_sim --events 100000 --out data # run the simulation
    make plot           # gnuplot scripts/plot_all.gp (run from the project root)

Useful options: `--energy-eV`, `--pde`, `--sipm-gain`, `--reflectivity`,
`--light-yield`, `--quench`, `--attenuation-mm`, `--photons-per-cell`,
`--cf-fF`, `--fers-range HG|LG`, `--shaper-gain`, `--adc-bits`, `--adc-fs`,
`--adc-noise-lsb`, `--threshold-adc`, `--fast-shaper-ns`, `--tot-lsb-ns`,
`--tot-bits`, `--seed`. See `--help`.

## Output (all in `data/`)

| file | content |
|---|---|
| `run_info.txt` | config echo + derived quantities + readout chain (charge/phe, gains, ADC/phe, ToT settings) |
| `events.dat` | per captured event: x, y, z, n_photons, n_reach_sipm, total_phe, total_adc, tot_max [LSB] |
| `depth_hist.dat` / `depth_model.dat` | interaction depth histogram + exponential model |
| `total_phe_hist.dat` | total phe spectrum per captured neutron |
| `total_adc_hist.dat` | total ADC spectrum (sum over 64 A5202 channels) |
| `pixel_mean.dat` | 8x8 matrix of mean phe per pixel (gnuplot `matrix`) |
| `pixel_adc_mean.dat` | 8x8 matrix of mean ADC counts per A5202 channel |
| `pixel_hist.dat` | per-pixel phe spectra, one data set per pixel (index = row*8+col) |
| `pixel_adc_hist.dat` | per-channel ADC spectra (multiphoton ladder), one data set per pixel |
| `pixel_tot_hist.dat` | per-channel ToT spectra in LSB (9-bit), one data set per pixel |
| `ce_vs_z.dat`, `ce_vs_x.dat` | optical collection efficiency profiles |
| `plots/*.png` | gnuplot figures (phe/ADC/ToT spectra, maps, depth, CE, event map) |

## Method notes

- Neutrons enter perpendicular to the 25.6x25.6 mm face at z = 0; the interaction
  depth is sampled as z = -lambda ln(1-u), u uniform in [0,1). Neutrons with
  z > 4 mm are counted as transmitted.
- Photon transport is done per photon with a random walk between the 6 faces.
  A collection-efficiency map (CE + per-pixel escape probability, 10x10x6
  cells by default) is precomputed once at startup; each event then draws
  Binomial(n_photons, CE), distributes the photons over the 64 pixels + gap
  with a multinomial, converts to phe with Binomial(n, PDE), then to ADC via
  the FERS chain, and computes ToT in LSB from the ADC amplitude.
- At this stage the energy deposited is always the full Q value (no gamma
  background, no partial energy escape), and there is no SiPM crosstalk
  (7% on the S14161), afterpulsing or pixel recovery/saturation (3531
  pixels per channel, far above the ~40 phe/channel here). The ADC saturates
  per channel at 8191 (HG: above ~62 phe).

## Possible next stages

Birks quenching with stopping powers instead of a single quench factor,
wavelength-dependent PDE, Maxwell-Boltzmann neutron spectrum, SiPM optical
crosstalk (7%)/afterpulsing and pixel saturation, energy resolution from phe
statistics, gamma background, absolute time stamps (A5203 picoTDC, 3.125 ps LSB).

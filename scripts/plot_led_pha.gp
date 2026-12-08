# overlay: measured PHA HG LED spectrum (data/led_measured_pha_hg.dat, extracted from PNG)
# vs simulation LED mode on one pixel (data_led/total_adc_hist.dat)
# run after: ./build/detector_sim --mode led --led-pixel 19 --led-mu 22.1 --fers-range HG \
#     --cf-fF 209 --shaper-gain 1.0 --threshold-adc 250 --zs 1 --adc-noise-lsb 8 --events 200000 --out data_led
reset
set terminal pngcairo size 900,650 enhanced font 'Arial,12'
set output 'data_led/plots/led_pha_compare.png'
set xlabel 'PHA ADC channels [13-bit HG]'
set ylabel 'normalized counts'
set title 'PHA HG, LED on single pixel (Brd0 Ch19): measured vs simulation'
stats 'data_led/total_adc_hist.dat' using 2 nooutput
snorm = STATS_sum
mfile = 'data/led_measured_pha_hg.dat'
have_meas = (strstrt(system('test -f '.mfile.' && echo 1 || echo 0'), '1') > 0)
if (have_meas) {
  stats mfile using 2 nooutput
  mnorm = STATS_sum
  plot mfile using 1:($2/mnorm) with lines lw 2 lc rgb 'red' title 'measured (PNG extraction)', \
       'data_led/total_adc_hist.dat' using 1:($2/snorm) with boxes fs solid 0.3 lc rgb '#3b6fb6' title 'simulation (LED mode)'
} else {
  print 'plot_led_pha.gp: '.mfile.' not found, plotting simulation only'
  plot 'data_led/total_adc_hist.dat' using 1:($2/snorm) with boxes fs solid 0.3 lc rgb '#3b6fb6' title 'simulation (LED mode) [measured file missing]'
}

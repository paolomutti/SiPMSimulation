# standalone: run after an LED-mode simulation with --out data_led
# gnuplot scripts/plot_led.gp   (from the project root)
# Note: data/led_measured.dat (extracted from the measured PNG spectrum) is NOT in git;
# if it is missing, only the simulation curve is plotted.
reset
set terminal pngcairo size 900,650 enhanced font 'Arial,12'
set output 'data_led/plots/led_compare.png'
set xlabel 'ADC channels [13-bit]'
set ylabel 'normalized counts'
set title 'Pulsed LED multiphoton spectrum, single pixel (HG): measured vs simulation'

stats 'data_led/total_adc_hist.dat' using 2 nooutput
snorm = STATS_sum

mfile = 'data/led_measured.dat'
have_meas = (strstrt(system('test -f '.mfile.' && echo 1 || echo 0'), '1') > 0)
if (have_meas) {
  stats mfile using 2 nooutput
  mnorm = STATS_sum
  plot mfile using 1:($2/mnorm) with linespoints pt 7 ps 0.4 lw 1 lc rgb 'red' title 'measured (extracted from PNG)', \
       'data_led/total_adc_hist.dat' using 1:($2/snorm) with boxes fs solid 0.4 lc rgb '#3b6fb6' title 'simulation (LED mode)'
} else {
  print 'plot_led.gp: '.mfile.' not found, plotting simulation only'
  plot 'data_led/total_adc_hist.dat' using 1:($2/snorm) with boxes fs solid 0.4 lc rgb '#3b6fb6' title 'simulation (LED mode) [measured file missing]'
}

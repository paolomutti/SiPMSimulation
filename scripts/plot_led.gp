# standalone: run after an LED-mode simulation with --out data_led
# gnuplot -e "" scripts/plot_led.gp   (from the project root)
set terminal pngcairo size 900,650 enhanced font 'Arial,12'
set output 'data_led/plots/led_compare.png'
set xlabel 'ADC channels [13-bit]'
set ylabel 'normalized counts'
set title 'Pulsed LED multiphoton spectrum, single pixel (HG): measured vs simulation'
stats 'data/led_measured.dat' using 2 nooutput
mnorm = STATS_sum
stats 'data_led/total_adc_hist.dat' using 2 nooutput
snorm = STATS_sum
plot 'data/led_measured.dat' using 1:($2/mnorm) with linespoints pt 7 ps 0.4 lw 1 lc rgb 'red' title 'measured (extracted from PNG)', \
     'data_led/total_adc_hist.dat' using 1:($2/snorm) with boxes fs solid 0.4 lc rgb '#3b6fb6' title 'simulation (LED mode)'

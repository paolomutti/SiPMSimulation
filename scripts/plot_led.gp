# standalone: run after an LED-mode simulation with --out data_led  -- raw counts, simulation only
# gnuplot scripts/plot_led.gp   (from the project root)
reset
set terminal pngcairo size 900,650 enhanced font 'Arial,12'
set output 'data_led/plots/led_compare.png'
set xlabel 'ADC channels [13-bit]'
set ylabel 'counts'
set title 'Pulsed LED multiphoton spectrum, single pixel (HG) - simulation (raw counts)'
plot 'data_led/total_adc_hist.dat' using 1:2 with boxes fs solid 0.4 lc rgb '#3b6fb6' title 'simulation (LED mode)'

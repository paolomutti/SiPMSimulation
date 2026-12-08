# simulation-only PHA HG LED spectrum on one pixel (data_led/total_adc_hist.dat), raw counts
# run after: ./build/detector_sim --mode led --led-pixel 19 --led-mu 22.1 --fers-range HG \
#     --cf-fF 209 --shaper-gain 1.0 --threshold-adc 250 --zs 1 --adc-noise-lsb 8 --events 200000 --out data_led
reset
set terminal pngcairo size 900,650 enhanced font 'Arial,12'
set output 'data_led/plots/led_pha_compare.png'
set xlabel 'PHA ADC channels [13-bit HG]'
set ylabel 'counts'
set title 'PHA HG, LED on single pixel (Brd0 Ch19) - simulation (raw counts)'
plot 'data_led/total_adc_hist.dat' using 1:2 with boxes fs solid 0.3 lc rgb '#3b6fb6' title 'simulation (LED mode)'

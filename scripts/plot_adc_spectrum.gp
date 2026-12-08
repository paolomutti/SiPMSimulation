reset
set terminal pngcairo size 900,650 enhanced font 'Arial,12'
set output 'data/plots/total_adc_spectrum.png'
set xlabel 'total charge per captured neutron [ADC counts, sum over 64 A5202 channels]'
set ylabel 'counts'
set title 'FERS A5202 PHA spectrum (13-bit ADC): GS20 24x24x4 mm + S14161-3050AS-08'
stats 'data/total_adc_hist.dat' using ($1*$2) nooutput
sum_xy = STATS_sum
stats 'data/total_adc_hist.dat' using 2 nooutput
mean_adc = sum_xy / STATS_sum
set arrow from mean_adc, graph 0 to mean_adc, graph 1 nohead lc rgb 'red' dt 2
plot 'data/total_adc_hist.dat' using 1:2 with boxes fs solid 0.6 lc rgb '#6a3d9a' \
     title sprintf('captured events (mean = %.1f ADC)', mean_adc)

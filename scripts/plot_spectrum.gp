reset
set terminal pngcairo size 900,650 enhanced font 'Arial,12'
set output 'data/plots/total_phe_spectrum.png'
set xlabel 'total photoelectrons per captured neutron [phe]'
set ylabel 'counts'
set title 'Thermal neutron capture spectrum: GS20 24x24x4 mm + S14161-3050AS-08'
stats 'data/total_phe_hist.dat' using ($1*$2) nooutput
sum_xy = STATS_sum
stats 'data/total_phe_hist.dat' using 2 nooutput
mean_phe = sum_xy / STATS_sum
set arrow from mean_phe, graph 0 to mean_phe, graph 1 nohead lc rgb 'red' dt 2
plot 'data/total_phe_hist.dat' using 1:2 with boxes fs solid 0.6 lc rgb '#3b6fb6' \
     title sprintf('captured events (mean = %.1f phe)', mean_phe)

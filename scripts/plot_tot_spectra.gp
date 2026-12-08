reset
set terminal pngcairo size 900,650 enhanced font 'Arial,12'
set output 'data/plots/pixel_tot_spectra.png'
set xlabel 'ToT [LSB] (9-bit register, max 511 LSB; 1 LSB = 0.5 ns)'
set ylabel 'counts'
set title 'Time-over-threshold spectra of central pixels (fast shaper, threshold in ADC)'
plot 'data/pixel_tot_hist.dat' index 57 using 1:2 with boxes fs solid 0.5 lc rgb '#d62728' title 'A5202 ch 57 (phys 3,3)', \
     'data/pixel_tot_hist.dat' index 58 using 1:2 with boxes fs solid 0.5 lc rgb '#2ca02c' title 'A5202 ch 58 (phys 3,4)', \
     'data/pixel_tot_hist.dat' index 0  using 1:2 with boxes fs solid 0.5 lc rgb '#1f77b4' title 'A5202 ch 0 (phys 4,3)', \
     'data/pixel_tot_hist.dat' index 3  using 1:2 with boxes fs solid 0.5 lc rgb '#9467bd' title 'A5202 ch 3 (phys 4,4)'
set output 'data/plots/pixel_tot_spectra_zoom.png'
set xrange [0:250]
set title 'ToT zoom: 0-250 LSB'
plot 'data/pixel_tot_hist.dat' index 3  using 1:2 with boxes fs solid 0.6 lc rgb '#9467bd' title 'A5202 ch 3 (phys 4,4)', \
     'data/pixel_tot_hist.dat' index 57 using 1:2 with boxes fs solid 0.6 lc rgb '#d62728' title 'A5202 ch 57 (phys 3,3)'

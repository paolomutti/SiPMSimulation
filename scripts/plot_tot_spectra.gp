set terminal pngcairo size 900,650 enhanced font 'Arial,12'
set output 'data/plots/pixel_tot_spectra.png'
set xlabel 'ToT [LSB] (9-bit register, max 511 LSB; 1 LSB = 0.5 ns)'
set ylabel 'counts'
set title 'Time-over-threshold spectra of central pixels (fast shaper 15 ns, threshold 44 ADC)'
plot 'data/pixel_tot_hist.dat' index 27 using 1:2 with boxes fs solid 0.5 lc rgb '#d62728' title 'pixel (3,3)', \
     'data/pixel_tot_hist.dat' index 28 using 1:2 with boxes fs solid 0.5 lc rgb '#2ca02c' title 'pixel (3,4)', \
     'data/pixel_tot_hist.dat' index 35 using 1:2 with boxes fs solid 0.5 lc rgb '#1f77b4' title 'pixel (4,3)', \
     'data/pixel_tot_hist.dat' index 36 using 1:2 with boxes fs solid 0.5 lc rgb '#9467bd' title 'pixel (4,4)'
set arrow from 44, graph 0 to 44, graph 1 nohead lc rgb 'black' dt 2
set output 'data/plots/pixel_tot_spectra_zoom.png'
set xrange [0:250]
set title 'ToT zoom: 0-250 LSB (threshold region at 44 ADC ~ 0 LSB)'
plot 'data/pixel_tot_hist.dat' index 36 using 1:2 with boxes fs solid 0.6 lc rgb '#9467bd' title 'pixel (4,4)', \
     'data/pixel_tot_hist.dat' index 27 using 1:2 with boxes fs solid 0.6 lc rgb '#d62728' title 'pixel (3,3)'

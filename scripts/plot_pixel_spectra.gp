reset
set terminal pngcairo size 900,650 enhanced font 'Arial,12'
set output 'data/plots/pixel_spectra.png'
set xlabel 'phe in pixel'
set ylabel 'counts'
set title 'Per-pixel phe spectra (data set index = A5202 channel, Hamamatsu panel map applied)'
plot 'data/pixel_hist.dat' index 57 using 1:2 with boxes fs solid 0.5 lc rgb '#d62728' title 'A5202 ch 57 (phys 3,3)', \
     'data/pixel_hist.dat' index 58 using 1:2 with boxes fs solid 0.5 lc rgb '#2ca02c' title 'A5202 ch 58 (phys 3,4)', \
     'data/pixel_hist.dat' index 0  using 1:2 with boxes fs solid 0.5 lc rgb '#1f77b4' title 'A5202 ch 0 (phys 4,3)', \
     'data/pixel_hist.dat' index 3  using 1:2 with boxes fs solid 0.5 lc rgb '#9467bd' title 'A5202 ch 3 (phys 4,4)', \
     'data/pixel_hist.dat' index 47 using 1:2 with boxes fs solid 0.5 lc rgb '#7f7f7f' title 'A5202 ch 47 (phys 0,0 corner)'

set terminal pngcairo size 900,650 enhanced font 'Arial,12'
set output 'data/plots/pixel_spectra.png'
set xlabel 'phe in pixel'
set ylabel 'counts'
set title 'Per-pixel phe spectra (data set index = row*8+col in data/pixel_hist.dat)'
plot 'data/pixel_hist.dat' index 27 using 1:2 with boxes fs solid 0.5 lc rgb '#d62728' title 'pixel (3,3)', \
     'data/pixel_hist.dat' index 28 using 1:2 with boxes fs solid 0.5 lc rgb '#2ca02c' title 'pixel (3,4)', \
     'data/pixel_hist.dat' index 35 using 1:2 with boxes fs solid 0.5 lc rgb '#1f77b4' title 'pixel (4,3)', \
     'data/pixel_hist.dat' index 36 using 1:2 with boxes fs solid 0.5 lc rgb '#9467bd' title 'pixel (4,4)', \
     'data/pixel_hist.dat' index 0  using 1:2 with boxes fs solid 0.5 lc rgb '#7f7f7f' title 'pixel (0,0) corner'

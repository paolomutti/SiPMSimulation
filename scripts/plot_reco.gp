reset
set terminal pngcairo size 900,650 enhanced font 'Arial,12'
set output 'data/plots/reco_diff.png'
set xrange [-3:3]
set xlabel 'reconstructed - true interaction position [mm]'
set ylabel 'counts'
set title 'Reconstruction error, physical mm (weights: PHA / ToT; ML template fit; NN), +/-3 mm, 0.1 mm bins'
plot 'data/reco_diff.dat' using 1:2 with histeps lw 2 lc rgb '#d62728' title 'PHA dx', \
     'data/reco_diff.dat' using 1:3 with histeps lw 2 lc rgb '#1f77b4' title 'PHA dy', \
     'data/reco_diff.dat' using 1:4 with histeps lw 2 lc rgb '#2ca02c' title 'ToT dx', \
     'data/reco_diff.dat' using 1:5 with histeps lw 2 lc rgb '#9467bd' title 'ToT dy', \
     'data/reco_diff.dat' using 1:6 with histeps lw 3 lc rgb 'black' title 'ML dx', \
     'data/reco_diff.dat' using 1:7 with histeps lw 3 lc rgb '#ff7f0e' title 'ML dy', \
     'data/reco_diff.dat' using 1:8 with histeps lw 2 lc rgb '#e377c2' title 'NN dx', \
     'data/reco_diff.dat' using 1:9 with histeps lw 2 lc rgb '#8c564b' title 'NN dy'

reset
set terminal pngcairo size 850,750 enhanced font 'Arial,12'
set output 'data/plots/reco_scatter.png'
set xlabel 'x [mm]'
set ylabel 'y [mm]'
set xrange [-12.8:12.8]
set yrange [-12.8:12.8]
set title 'Reconstruction vs true interaction point (physical coordinates; panel map used only for channel labels)'
plot 'data/reco_events.dat' using 1:2 with points ps 0.3 lc rgb 'black' title 'true (x,y)', \
     'data/reco_events.dat' using 3:4 with points ps 0.3 lc rgb '#d62728' title 'PHA CoG (x,y)', \
     'data/reco_events.dat' using 5:6 with points ps 0.3 lc rgb '#1f77b4' title 'ToT CoG (x,y)', \
     'data/reco_events.dat' using 7:8 with points ps 0.3 lc rgb '#ff7f0e' title 'ML fit (x,y)', \
     'data/reco_events.dat' using 9:10 with points ps 0.3 lc rgb '#e377c2' title 'NN (x,y)'

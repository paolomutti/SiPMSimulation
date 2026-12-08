reset
set terminal pngcairo size 900,650 enhanced font 'Arial,12'
set output 'data/plots/interaction_depth.png'
set xlabel 'interaction depth z [mm] (0 = entrance face, 4 = SiPM-coupled face)'
set ylabel 'counts'
set title 'Li-6 capture depth in GS20 (exponential from 940 b cross section)'
plot 'data/depth_hist.dat' using 1:2 with boxes fs solid 0.6 lc rgb '#3b6fb6' title 'simulation', \
     'data/depth_model.dat' using 1:2 with lines lw 2 lc rgb 'red' title '1-exp(-Sigma z) model'

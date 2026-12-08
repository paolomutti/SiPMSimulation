reset
set terminal pngcairo size 850,750 enhanced font 'Arial,12'
set output 'data/plots/interaction_map.png'
set pm3d map
set cblabel 'total phe per event'
set xlabel 'x [mm]'
set ylabel 'y [mm]'
set title 'Interaction positions in the scintillator, colored by total phe'
splot 'data/events.dat' using 2:3:7 with points palette pt 5 ps 0.4 title ''

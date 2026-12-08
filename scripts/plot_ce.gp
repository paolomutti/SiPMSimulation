reset
set terminal pngcairo size 900,650 enhanced font 'Arial,12'
set output 'data/plots/collection_efficiency.png'
set xlabel 'position [mm]'
set ylabel 'collection efficiency (photons reaching SiPM / emitted)'
set title 'Light collection vs position in the 24x24x4 mm GS20 (5 reflective faces)'
plot 'data/ce_vs_z.dat' using 1:2 with linespoints lw 2 pt 7 lc rgb '#d62728' title 'vs depth z', \
     'data/ce_vs_x.dat' using 1:2 with linespoints lw 2 pt 5 lc rgb '#1f77b4' title 'vs x'

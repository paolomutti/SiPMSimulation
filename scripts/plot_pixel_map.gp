set terminal pngcairo size 850,750 enhanced font 'Arial,12'
set output 'data/plots/pixel_mean_map.png'
set pm3d map
set palette rgbformulae 33,13,10
set cblabel 'mean phe per pixel'
set xlabel 'pixel column (x)'
set ylabel 'pixel row (y)'
set title 'Mean light map on S14161-3050AS-08 (8x8, 3x3 mm pixels, 3.2 mm pitch)'
splot 'data/pixel_mean.dat' matrix with pm3d title ''

set terminal pngcairo size 850,750 enhanced font 'Arial,12'
set output 'data/plots/pixel_adc_map.png'
set pm3d map
set palette rgbformulae 33,13,10
set cblabel 'mean ADC counts per channel'
set xlabel 'pixel column (x)'
set ylabel 'pixel row (y)'
set title 'Mean ADC map on the FERS A5202 channels (8x8, one per S14161 pixel)'
splot 'data/pixel_adc_mean.dat' matrix with pm3d title ''

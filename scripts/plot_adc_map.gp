reset
# mean phe map in PHYSICAL pixel layout (Hamamatsu panel map undone);
# each cell is labeled with its A5202 channel number (panel_map_labels.dat)
set terminal pngcairo size 850,750 enhanced font 'Arial,12'
set output 'data/plots/pixel_adc_map.png'
set palette defined (0 'white', 0.2 'blue', 1 'red')  # zero = white, rest kept blue->red
set cblabel 'mean ADC counts per physical pixel'
set xlabel 'pixel column (x)'
set ylabel 'pixel row (y)'
set xrange [-0.5:7.5]
set yrange [-0.5:7.5]
set title 'Mean ADC map on S14161-3050AS-08, physical layout (cell labels = A5202 channel, FERS A5202)'
plot 'data/pixel_adc_mean_phys.dat' using 1:2:3 with image title '', \
     'data/panel_map_labels.dat' using 1:2:3 with labels offset 0,0.5 font 'Arial,9' tc rgb 'black' title 'A5202 ch'

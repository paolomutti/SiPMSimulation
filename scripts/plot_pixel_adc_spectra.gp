reset
set terminal pngcairo size 900,650 enhanced font 'Arial,12'
set xlabel 'ADC counts per A5202 channel [13-bit]'
set ylabel 'counts'
set title 'Multiphoton ADC spectra of central pixels (data set index = A5202 channel)'
set output 'data/plots/pixel_adc_spectra.png'
plot 'data/pixel_adc_hist.dat' index 57 using 1:2 with boxes fs solid 0.5 lc rgb '#d62728' title 'A5202 ch 57 (phys 3,3)', \
     'data/pixel_adc_hist.dat' index 58 using 1:2 with boxes fs solid 0.5 lc rgb '#2ca02c' title 'A5202 ch 58 (phys 3,4)', \
     'data/pixel_adc_hist.dat' index 0  using 1:2 with boxes fs solid 0.5 lc rgb '#1f77b4' title 'A5202 ch 0 (phys 4,3)', \
     'data/pixel_adc_hist.dat' index 3  using 1:2 with boxes fs solid 0.5 lc rgb '#9467bd' title 'A5202 ch 3 (phys 4,4)'
set output 'data/plots/pixel_adc_spectra_zoom.png'
set xrange [0:1500]
set title 'Zoom on the low-charge region: phe peak ladder (spacing = ADC/phe)'
plot 'data/pixel_adc_hist.dat' index 3  using 1:2 with boxes fs solid 0.6 lc rgb '#9467bd' title 'A5202 ch 3 (phys 4,4), 0-1500 ADC', \
     'data/pixel_adc_hist.dat' index 57 using 1:2 with boxes fs solid 0.6 lc rgb '#d62728' title 'A5202 ch 57 (phys 3,3), 0-1500 ADC'

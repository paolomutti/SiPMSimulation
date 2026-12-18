# live view: start this FIRST from the PROJECT ROOT, then run
#   ./build/detector_sim --live
# PHYSICAL pixel layout in mm (hit cluster centered on the true point);
# each pixel labeled with its A5202 channel (live/panel_map.dat);
# red circle = true interaction point; color = photons per pixel (raw, threshold not applied;
# column 4 of pixels.dat carries the post-ZS ADC if you want color by ADC: using 1:2:4)
reset
if (!exists("LIVETERM")) {
  if (exists("GPVAL_TERMINALS")) {
    terms = GPVAL_TERMINALS
    if (strstrt(terms, "wxt") > 0) LIVETERM = "wxt"
    else if (strstrt(terms, "qt") > 0) LIVETERM = "qt"
    else if (strstrt(terms, "x11") > 0) LIVETERM = "x11"
    else if (strstrt(terms, "aqua") > 0) LIVETERM = "aqua"
    else LIVETERM = "pngcairo"
  } else {
    LIVETERM = "x11"
  }
}
print "live plot terminal: ", LIVETERM
eval "set terminal ".LIVETERM." size 850,750 enhanced font 'Arial,12' title 'detector_sim live'"
if (LIVETERM eq "pngcairo") set output 'live/live.png'
set palette defined (0 'white', 0.2 'blue', 1 'red')  # zero = white, rest kept blue->red
set cblabel 'photons per pixel'
set xlabel 'x [mm]'
set ylabel 'y [mm]'
set xrange [-12.8:12.8]
set yrange [-12.8:12.8]
mx = 0.0
my = 0.0
ev = 0
nframes = 100
do for [i=1:nframes] {
  plot 'live/true.dat' using (mx=$1):(my=$2):(ev=$3) with points pt 0 notitle
  set object 1 circle at mx,my size 1.6 front fs empty border lc rgb 'red' lw 2
  plot 'live/pixels.dat' using 1:2:3 with image title sprintf('event %d, true interaction (%.2f, %.2f) mm', ev, mx, my), \
       'live/panel_map.dat' using 1:2:3 with labels offset 0,0.45 font 'Arial,8' tc rgb 'black' title 'A5202 ch', \
       'live/true.dat' using 1:2 with points pt 7 ps 1.6 lc rgb 'red' title 'true interaction point'
  pause 0.5
}
pause mouse close


set terminal pdfcairo enhanced color size 7.0,3.5 font "DejaVu Sans,11"
set datafile separator comma
set grid back lc rgb '#dddddd'
set key outside top center horizontal
set samples 1000
set xrange [0:20]
set xlabel 'Time t (unit-frequency oscillator)'
set ylabel 'Accepted displacement'
set output 'figures/oscillator.pdf'
plot cos(x) w l lw 2 lc rgb '#333333' title 'Exact cos(t)', 'figures/oscillator.csv' u 1:3 w lp pt 7 ps 0.35 lw 1.5 lc rgb '#12619a' title 'DG h=0.5', '' u 1:4 w p pt 6 ps 0.7 lc rgb '#bc522c' title 'DG h=1'
set output 'figures/energy.pdf'
set ylabel 'Endpoint energy / initial energy'
set yrange [0.55:1.02]
plot 1 w l dt 2 lc rgb '#333333' title 'Exact', 'figures/oscillator.csv' u 1:5 w lp pt 7 ps 0.3 lw 2 lc rgb '#12619a' title 'DG h=0.5', '' u 1:6 w p pt 6 lc rgb '#bc522c' title 'DG h=1'
set output 'figures/amplification.pdf'
set xlabel 'Resolved frequency x = omega h'
set ylabel 'Amplitude retained per slab'
set xrange [0:10]
set yrange [0:1.05]
plot sqrt((36+4*x*x)/(36+4*x*x+x**4)) w l lw 2 lc rgb '#12619a' title '|r(i omega h)|', 1 w l dt 2 lc rgb '#333333' title 'No numerical damping'

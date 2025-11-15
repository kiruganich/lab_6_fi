set terminal png size 800,600
set output 'equation5.png'
set xlabel 'x'
set ylabel 'F(x)'
set title 'Уравнение 5: F(x) = sqrt(1 - x) - tan(x)'
set grid
set xrange [0:1]
set yrange [-2:2]
plot sqrt(1 - x) - tan(x) title 'F(x)' with lines lw 2
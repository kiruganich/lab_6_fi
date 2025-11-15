set terminal png size 800,600
set output 'equation6.png'
set xlabel 'x'
set ylabel 'F(x)'
set title 'Уравнение 6: F(x) = x + cos(x^{0.52} + 2)'
set grid
set xrange [0.5:1]
set yrange [-0.5:0.5]
plot x + cos(x**0.52 + 2) title 'F(x)' with lines lw 2
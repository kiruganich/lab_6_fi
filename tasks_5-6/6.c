#include <stdio.h>
#include <math.h>
#include <stdbool.h>

#define DELTA 1e-6

typedef double (*func)(double);

typedef struct {
    double result;
    int count;
    bool correct;
} out;
// Уравнение
double eq6(double x) {
    return x + cos(pow(x, 0.52) + 2);
}

// x = φ(x)
double phi_eq6(double x) {
    return -cos(pow(x, 0.52) + 2);
}

// Численная производная
double df(func f, double x) {
    double dx = pow(2, -26);
    return (f(x + dx) - f(x - dx)) / (2 * dx);
}

// Дихотомия
out dih(func f, double a, double b) {
    out res;
    res.correct = true;
    res.count = 0;

    if (f(a) * f(b) >= 0) {
        res.correct = false;
        res.result = 0.0;
        return res;
    }

    while ((b - a) > DELTA) {
        res.count++;
        double c = (a + b) / 2.0;
        if (f(c) * f(b) < 0) {
            a = c;
        } else {
            b = c;
        }
    }

    res.result = (a + b) / 2.0;
    return res;
}

// Метод итераций
out iter(func phi, double a, double b) {
    out res;
    res.correct = true;
    res.count = 0;

    double x0 = (a + b) / 2.0;
    double x1;

    while (true) {
        x1 = phi(x0);
        res.count++;

        if (fabs(x1 - x0) < DELTA) {
            res.result = x1;
            return res;
        }

        if (res.count > 1000) {
            res.correct = false;
            res.result = x1;
            return res;
        }

        x0 = x1;
    }
}

// Метод Ньютона
out newton(func f, double a, double b) {
    out res;
    res.correct = true;
    res.count = 0;

    double x0 = (a + b) / 2.0;
    double x1;

    while (true) {
        double f_val = f(x0);
        double f_prime_val = df(f, x0);

        if (fabs(f_prime_val) < 1e-10) {
            res.correct = false;
            res.result = x0;
            return res;
        }

        x1 = x0 - f_val / f_prime_val;
        res.count++;

        if (fabs(x1 - x0) < DELTA) {
            res.result = x1;
            return res;
        }

        if (res.count > 1000) {
            res.correct = false;
            res.result = x1;
            return res;
        }

        x0 = x1;
    }
}

int main() {
    double a = 0.0, b = 1.0;

    printf("=== Уравнение: x + cos(x ** 0.52 + 2) ===\n");

    out r1 = dih(eq6, a, b);
    if (r1.correct) {
        printf("Дихотомия: x=%.8f, итер=%d, F(x)=%.8e\n", r1.result, r1.count, eq6(r1.result));
    } else {
        printf("Дихотомия: ошибка (F(a)*F(b)>=0)\n");
    }

    out r2 = iter(phi_eq6, a, b);
    if (r2.correct) {
        printf("Итерации: x=%.8f, итер=%d, F(x)=%.8e\n", r2.result, r2.count, eq6(r2.result));
    } else {
        printf("Итерации: не сошлись за 1000 итераций\n");  
    }

    out r3 = newton(eq6, a, b);
    if (r3.correct) {
        printf("Ньютон: x=%.8f, итер=%d, F(x)=%.8e\n", r3.result, r3.count, eq6(r3.result));
    } else {
        printf("Ньютон: ошибка (производная=0 или расходимость)\n");
    }

    return 0;
}
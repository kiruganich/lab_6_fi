#include <stdio.h>
#include <math.h>
#include <stdbool.h>

#define DELTA 1e-6
#define N_CHECK 100
#define lambda 0.1

typedef double (*func)(double);

typedef struct {
    double result;
    int count;
    bool correct;
} out;

// Уравнение 5
double eq5(double x) {
     return sqrt(1 - x) - tan(x); 
    }

// Уравнение 6
double eq6(double x) {
     return x + cos(pow(x, 0.52) + 2); 
    }

// С преобразованиями
double phi5(double x) {
    return x + lambda * (sqrt(1 - x) - tan(x));
}
double phi6(double x) {
    return -cos(pow(x, 0.52) + 2);
}

// Численные производные
double df(func f, double x) {
    double dx = pow(2, -26);
    return (f(x + dx) - f(x - dx)) / (2 * dx);
}

// Проверка итераций: |φ'(x)| < 1
bool check_iteration_condition(func phi, double a, double b) {
    double step = (b - a) / N_CHECK;
    for (int i = 0; i <= N_CHECK; i++) {
        double x = a + i * step;
        if (x > b) x = b;
        if (fabs(df(phi, x)) >= 1.0) {
            return false;
        }
    }
    return true;
}

// Методы

out dih(func f, double a, double b) {
    out res = {0}; res.correct = true;
    if (f(a) * f(b) >= 0) { res.correct = false; return res; }
    while ((b - a) > DELTA) {
        res.count++;
        double c = (a + b) / 2.0;
        if (f(c) * f(b) < 0) a = c; else b = c;
    }
    res.result = (a + b) / 2.0;
    return res;
}

out iter(func phi, double a, double b) {
    out res = {0}; res.correct = true;
    if (!check_iteration_condition(phi, a, b)) {
        res.correct = false;
        return res;
    }
    double x0 = (a + b) / 2.0, x1;
    while (1) {
        x1 = phi(x0); res.count++;
        if (fabs(x1 - x0) < DELTA) { res.result = x1; return res; }
        if (res.count > 1000) { res.correct = false; return res; }
        x0 = x1;
    }
}

out newton(func f, double a, double b) {
    out res = {0}; res.correct = true;
    double x0 = (a + b) / 2.0, x1;
    while (1) {
        double f_val = f(x0);
        double f_prime = df(f, x0);
        if (fabs(f_prime) < 1e-12) { res.correct = false; return res; }
        x1 = x0 - f_val / f_prime;
        res.count++;
        if (fabs(x1 - x0) < DELTA) { res.result = x1; return res; }
        if (res.count > 500) { res.correct = false; return res; }
        x0 = x1;
    }
}

void solve_and_print(const char* name, func F, func phi, double a, double b) {
    printf("=== %s ===\n", name);
    out r1 = dih(F, a, b);
    out r2 = iter(phi, a, b);
    out r3 = newton(F, a, b);

    if (r1.correct) printf("Дихотомия:    x = %.8f, итер = %3d, F(x) = %.3e\n", r1.result, r1.count, F(r1.result));
    else printf("Дихотомия:    ошибка\n");

    if (r2.correct) printf("Итерации:     x = %.8f, итер = %3d, F(x) = %.3e\n", r2.result, r2.count, F(r2.result));
    else printf("Итерации:     условие сходимости не выполнено (попробуйте другое φ)\n");

    if (r3.correct) printf("Ньютон:       x = %.8f, итер = %3d, F(x) = %.3e\n", r3.result, r3.count, F(r3.result));
    else printf("Ньютон:       ошибка (F' ≈ 0 или расходимость)\n");
    printf("\n");
}

int main() {
    solve_and_print("Уравнение 5: sqrt(1 - x) - tan(x) = 0 на [0, 1]", eq5, phi5, 0.0, 1.0);
    solve_and_print("Уравнение 6: x + cos(x^0.52 + 2) = 0 на [0.5, 1]", eq6, phi6, 0.5, 1.0);
    return 0;
}
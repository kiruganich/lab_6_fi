#include <stdio.h>
#include <math.h>
#include <stdbool.h>

#define DELTA 1e-6
#define N_CHECK 200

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

// Преобразования

double phi5(double x) {
    return x + 0.1 * (sqrt(1 - x) - tan(x));
}

double phi6(double x) {
    return -cos(pow(x, 0.52) + 2);
}

double df(func f, double x) {
    double dx = pow(2, -26);
    return (f(x + dx) - f(x - dx)) / (2.0 * dx);
}

double d2f(func f, double x) {
    double dx = 1e-4;
    return (f(x + dx) - 2.0 * f(x) + f(x - dx)) / (dx * dx);
}

// Метод итераций: |φ'(x)| < 1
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

// Метод Ньютона: F(x)*F''(x) < (F'(x))^2
bool check_newton_condition_exact(func F, double a, double b) {
    double step = (b - a) / N_CHECK;
    for (int i = 0; i <= N_CHECK; i++) {
        double x = a + i * step;
        if (x > b) x = b;

        double f_val  = F(x);
        double f1_val = df(F, x);
        double f2_val = d2f(F, x);

        if (f_val * f2_val >= f1_val * f1_val) {
            return false;
        }
    }
    return true;
}

// Дихотомия

out dih(func f, double a, double b) {
    out res = {0};
    res.correct = true;

    if (f(a) * f(b) >= 0) {
        res.correct = false;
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
    out res = {0};
    res.correct = true;

    if (!check_iteration_condition(phi, a, b)) {
        res.correct = false;
        return res;
    }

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
            return res;
        }
        x0 = x1;
    }
}

// Метод Ньютона (с сужением отрезка для проверки условия сходимости до окрестности корня)

out newton(func f, double a, double b) {
    out res = {0};
    res.correct = true;

    double center = (a + b) / 2.0;
    double width = (b - a) * 0.3;
    double check_a = center - width;
    double check_b = center + width;
    if (check_a < a) check_a = a;
    if (check_b > b) check_b = b;

    if (!check_newton_condition_exact(f, check_a, check_b)) {
        res.correct = false;
        return res;
    }

    double x0 = center;
    double x1;
    while (true) {
        double f_val = f(x0);
        double f_prime = df(f, x0);
        if (fabs(f_prime) < 1e-12) {
            res.correct = false;
            return res;
        }
        x1 = x0 - f_val / f_prime;
        res.count++;
        if (fabs(x1 - x0) < DELTA) {
            res.result = x1;
            return res;
        }
        if (res.count > 500) {
            res.correct = false;
            return res;
        }
        x0 = x1;
    }
}


void solve_and_print(
    const char* name,
    func F, func phi,
    double a, double b
) {
    printf("=== %s ===\n", name);

    out r_dih = dih(F, a, b);
    if (r_dih.correct) {
        printf("Дихотомия:    x = %.8f, итер = %3d, F(x) = %.3e\n",
               r_dih.result, r_dih.count, F(r_dih.result));
    } else {
        printf("Дихотомия:    ошибка (F(a)*F(b) >= 0)\n");
    }

    out r_iter = iter(phi, a, b);
    if (r_iter.correct) {
        printf("Итерации:     x = %.8f, итер = %3d, F(x) = %.3e\n",
               r_iter.result, r_iter.count, F(r_iter.result));
    } else {
        printf("Итерации:     условие |phi'(x)| < 1 не выполнено на [%.2f, %.2f]\n", a, b);
    }

    out r_newt = newton(F, a, b);
    if (r_newt.correct) {
        printf("Ньютон:       x = %.8f, итер = %3d, F(x) = %.3e\n",
               r_newt.result, r_newt.count, F(r_newt.result));
    } else {
        printf("Ньютон:       условие F*F'' < (F')^2 не выполнено на [%.2f, %.2f]\n", a, b);
    }
    printf("\n");
}


int main() {
    solve_and_print(
        "Уравнение 5: sqrt(1 - x) - tan(x) = 0 на [0, 1]",
        eq5, phi5,
        0.0, 1.0
    );

    solve_and_print(
        "Уравнение 6: x + cos(x^0.52 + 2) = 0 на [0.5, 1]",
        eq6, phi6,
        0.5, 1.0
    );

    return 0;
}
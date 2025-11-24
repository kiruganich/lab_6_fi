#include <stdio.h>
#include <math.h>
#include <stdbool.h>

#define DELTA 1e-6
#define N_CHECK 100  // количество точек для проверки условия сходимости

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
double phi5(double x) {
    return 1 - tan(x) * tan(x);
}

// Уравнение 6
double eq6(double x) {
    return x + cos(pow(x, 0.52) + 2);
}
double phi6(double x) {
    return -cos(pow(x, 0.52) + 2);
}

// Численные производные
double df(func f, double x) {
    double dx = pow(2, -26);
    return (f(x + dx) - f(x - dx)) / (2 * dx);
}

double d2f(func f, double x) {
    double dx = pow(2, -13); // шаг для второй производной
    return (f(x + dx) - 2 * f(x) + f(x - dx)) / (dx * dx);
}

bool check_iteration_condition(func phi, double a, double b) {
    double step = (b - a) / N_CHECK;
    for (int i = 0; i <= N_CHECK; i++) {
        double x = a + i * step;
        if (x >= b) x = b;
        double deriv = fabs(df(phi, x));
        if (deriv >= 1.0) {
            return false;
        }
    }
    return true;
}

bool check_newton_condition(func F, double a, double b) {
    double step = (b - a) / N_CHECK;
    bool first_sign = false;
    bool sign_positive = true;

    for (int i = 0; i <= N_CHECK; i++) {
        double x = a + i * step;
        if (x >= b) x = b;

        double f_val = F(x);
        double f2_val = d2f(F, x);
        double product = f_val * f2_val;

        if (fabs(product) < 1e-12) continue;

        if (!first_sign) {
            sign_positive = (product > 0);
            first_sign = true;
        } else {
            if ((product > 0) != sign_positive) {
                return false;
            }
        }
    }
    return first_sign;
}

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

out iter(func phi, double a, double b) {
    out res = {0};
    res.correct = true;

    // Проверка условия сходимости из задания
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

out newton(func f, double a, double b) {
    out res = {0};
    res.correct = true;

    // Проверка достаточного условия сходимости из задания
    if (!check_newton_condition(f, a, b)) {
        res.correct = false;
        return res;
    }

    double x0 = (a + b) / 2.0;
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
        if (res.count > 1000) {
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
        printf("Итерации:     условие сходимости |phi'(x)| < 1 не выполнено\n");
    }

    out r_newt = newton(F, a, b);
    if (r_newt.correct) {
        printf("Ньютон:       x = %.8f, итер = %3d, F(x) = %.3e\n",
               r_newt.result, r_newt.count, F(r_newt.result));
    } else {
        printf("Ньютон:       условие F(x)*F''(x) > 0 не выполнено на [a,b]\n");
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

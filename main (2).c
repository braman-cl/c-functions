#include <stdio.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static double f(double x) {
    return tan((M_PI / 4.0) * x) - x - 3.0;
}

/* Похідна f'(x) = (pi/4) / cos^2(pi*x/4) - 1 */
static double df(double x) {
    double c = cos((M_PI / 4.0) * x);
    return (M_PI / 4.0) / (c * c) - 1.0;
}

/* 1. Метод бісекції */
static double root_bisection(double a, double b, double eps, int *iter) {
    *iter = 0;
    while (fabs(b - a) > eps && (*iter) < 10000) {
        (*iter)++;
        double mid = 0.5 * (a + b);
        if (f(a) * f(mid) <= 0.0) b = mid;
        else a = mid;
    }
    return 0.5 * (a + b);
}

/* 2. Метод хорд */
static double root_chord(double a, double b, double eps, int *iter) {
    *iter = 0;
    double x = a, prev;
    do {
        (*iter)++;
        prev = x;
        double fa = f(a), fb = f(b);
        if (fabs(fb - fa) < 1e-15) break;
        x = a - fa * (b - a) / (fb - fa);
        if (f(a) * f(x) <= 0.0) b = x;
        else a = x;
    } while (fabs(x - prev) > eps && fabs(f(x)) > eps && (*iter) < 10000);
    return x;
}

/* 3. Метод дотичних (Ньютона) */
static double root_newton(double x0, double eps, int *iter) {
    *iter = 0;
    double x = x0, prev;
    do {
        (*iter)++;
        prev = x;
        double d = df(x);
        if (fabs(d) < 1e-15) break;
        x = x - f(x) / d;
    } while (fabs(x - prev) > eps && fabs(f(x)) > eps && (*iter) < 10000);
    return x;
}

/* 4. Метод січних */
static double root_secant(double x0, double x1, double eps, int *iter) {
    *iter = 0;
    double x_prev = x0, x_curr = x1;
    while (fabs(x_curr - x_prev) > eps && fabs(f(x_curr)) > eps && (*iter) < 10000) {
        (*iter)++;
        double f_curr = f(x_curr), f_prev = f(x_prev);
        if (fabs(f_curr - f_prev) < 1e-15) break;
        double x_next = x_curr - f_curr * (x_curr - x_prev) / (f_curr - f_prev);
        x_prev = x_curr;
        x_curr = x_next;
    }
    return x_curr;
}

/* 5. Метод простої ітерації */
static double root_fixed_point(double x0, double eps, int *iter) {
    *iter = 0;
    double lambda = 0.05; /* малий крок для стійкої збіжності поблизу кореня */
    double x = x0, prev;
    do {
        (*iter)++;
        prev = x;
        x = x - lambda * f(x);
    } while (fabs(x - prev) > eps && fabs(f(x)) > eps && (*iter) < 100000);
    return x;
}

int main(void) {
    double a = 1.5, b = 1.9;
    double eps = 1e-6;
    int it_b, it_c, it_n, it_s, it_p;

    double rb = root_bisection(a, b, eps, &it_b);
    double rc = root_chord(a, b, eps, &it_c);
    double rn = root_newton(1.8, eps, &it_n);
    double rs = root_secant(1.6, 1.8, eps, &it_s);
    double rp = root_fixed_point(1.75, eps, &it_p);

    printf("Варіант 3: tg(pi*x/4) - x - 3 = 0, інтервал [%.2f; %.2f], eps = %.0e\n\n", a, b, eps);
    printf("Метод                 | Корінь       | Ітерацій | |f(x)|\n");
    printf("----------------------+--------------+----------+----------\n");
    printf("Бісекції              | %.8f | %8d | %.2e\n", rb, it_b, fabs(f(rb)));
    printf("Хорд                  | %.8f | %8d | %.2e\n", rc, it_c, fabs(f(rc)));
    printf("Дотичних (Ньютона)    | %.8f | %8d | %.2e\n", rn, it_n, fabs(f(rn)));
    printf("Січних                | %.8f | %8d | %.2e\n", rs, it_s, fabs(f(rs)));
    printf("Простої ітерації      | %.8f | %8d | %.2e\n", rp, it_p, fabs(f(rp)));

    return 0;
}
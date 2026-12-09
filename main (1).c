#include <stdio.h>
#include <math.h>

double f_int(double x) {
    return 2.0 * sqrt(x) * (1.0 + sqrt(x));
}

double exact_integral(double a, double b) {
    double Fa = (4.0 / 3.0) * pow(a, 1.5) + a * a;
    double Fb = (4.0 / 3.0) * pow(b, 1.5) + b * b;
    return Fb - Fa;
}

double rect_left(double a, double b, int n) {
    double h = (b - a) / n, sum = 0.0;
    for (int i = 0; i < n; i++) sum += f_int(a + i * h);
    return sum * h;
}

double rect_right(double a, double b, int n) {
    double h = (b - a) / n, sum = 0.0;
    for (int i = 1; i <= n; i++) sum += f_int(a + i * h);
    return sum * h;
}

double rect_mid(double a, double b, int n) {
    double h = (b - a) / n, sum = 0.0;
    for (int i = 0; i < n; i++) sum += f_int(a + (i + 0.5) * h);
    return sum * h;
}

double trapezoid(double a, double b, int n) {
    double h = (b - a) / n, sum = 0.5 * (f_int(a) + f_int(b));
    for (int i = 1; i < n; i++) sum += f_int(a + i * h);
    return sum * h;
}

double simpson(double a, double b, int n) {
    if (n % 2 != 0) n++;
    double h = (b - a) / n, sum = f_int(a) + f_int(b);
    for (int i = 1; i < n; i++) {
        sum += (i % 2 == 0 ? 2.0 : 4.0) * f_int(a + i * h);
    }
    return sum * h / 3.0;
}

int main(void) {
    double a = 1.0, b = 10.0, eps = 1e-5;
    double exact = exact_integral(a, b);

    int n_trap = 2;
    while (fabs(trapezoid(a, b, n_trap * 2) - trapezoid(a, b, n_trap)) > eps) {
        n_trap *= 2;
    }

    int n_simp = 2;
    while (fabs(simpson(a, b, n_simp * 2) - simpson(a, b, n_simp)) > eps) {
        n_simp *= 2;
    }

    printf("Точне значення:           %.8f\n", exact);
    printf("Трапеції (n=%d):        %.8f (похибка: %.2e)\n",
           n_trap * 2, trapezoid(a, b, n_trap * 2), fabs(trapezoid(a, b, n_trap * 2) - exact));
    printf("Сімпсон (n=%d):          %.8f (похибка: %.2e)\n",
           n_simp * 2, simpson(a, b, n_simp * 2), fabs(simpson(a, b, n_simp * 2) - exact));
    printf("Прямокутники ліві (n=%d): %.8f\n", n_trap * 2, rect_left(a, b, n_trap * 2));
    printf("Прямокутники праві(n=%d): %.8f\n", n_trap * 2, rect_right(a, b, n_trap * 2));
    printf("Прямокутники сер. (n=%d): %.8f\n", n_trap * 2, rect_mid(a, b, n_trap * 2));
    return 0;
}

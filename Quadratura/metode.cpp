#include "Functii.h"
#include <cmath>

double deriv2_mid(Functie f, double a, double b) {
    double x = (a + b) / 2.0;
    double h = (b - a) / 100.0;
    return (f(x - h) - 2.0 * f(x) + f(x + h)) / (h * h);
}

double deriv4_mid(Functie f, double a, double b) {
    double x = (a + b) / 2.0;
    double h = (b - a) / 100.0;
    return (f(x - 2 * h) - 4 * f(x - h) + 6 * f(x) - 4 * f(x + h) + f(x + 2 * h))
        / (h * h * h * h);
}

double deriv2_max(Functie f, double a, double b, int n) {
    double h = (b - a) / n, max_val = 0.0;
    for (int i = 1; i < n; ++i) {
        double x = a + i * h;
        double d2 = abs((f(x - h) - 2.0 * f(x) + f(x + h)) / (h * h));
        if (d2 > max_val) 
            max_val = d2;
    }
    return max_val;
}

double deriv4_max(Functie f, double a, double b, int n) {
    double h = (b - a) / n, max_val = 0.0;
    for (int i = 2; i < n - 2; ++i) {
        double x = a + i * h;
        double d4 = abs(
            (f(x - 2 * h) - 4 * f(x - h) + 6 * f(x) - 4 * f(x + h) + f(x + 2 * h))
            / (h * h * h * h));
        if (d4 > max_val)
            max_val = d4;
    }
    return max_val;
}

double metTrapez(Functie f, double a, double b) {
    return (b - a) / 2.0 * (f(a) + f(b));
}

Rezultat restTrapez(Functie f, double a, double b) {
    double L = b - a;
    Rezultat r;
    r.valoare = metTrapez(f, a, b);
    r.rest = -(L * L * L / 12.0) * deriv2_mid(f, a, b);
    r.margine = (L * L * L / 12.0) * deriv2_max(f, a, b);
    r.total = r.valoare + r.rest;
    return r;
}

double metSimpson(Functie f, double a, double b) {
    double m = (a + b) / 2.0;
    return (b - a) / 6.0 * (f(a) + 4.0 * f(m) + f(b));
}

Rezultat restSimpson(Functie f, double a, double b) {
    double L = b - a;
    Rezultat r;
    r.valoare = metSimpson(f, a, b);
    r.rest = -(pow(L, 5) / 2880.0) * deriv4_mid(f, a, b);
    r.margine = (pow(L, 5) / 2880.0) * deriv4_max(f, a, b);
    r.total = r.valoare + r.rest;
    return r;
}

double metNewtonSimpson(Functie f, double a, double b) {
    double x1 = (2.0 * a + b) / 3.0;
    double x2 = (a + 2.0 * b) / 3.0;
    return (b - a) / 8.0 * (f(a) + 3.0 * f(x1) + 3.0 * f(x2) + f(b));
}

Rezultat restNewtonSimpson(Functie f, double a, double b) {
    double L = b - a;
    Rezultat r;
    r.valoare = metNewtonSimpson(f, a, b);
    r.rest = -(std::pow(L, 5) / 6480.0) * deriv4_mid(f, a, b);
    r.margine = (std::pow(L, 5) / 6480.0) * deriv4_max(f, a, b);
    r.total = r.valoare + r.rest;
    return r;
}

double metTriunghi(Functie f, double a, double b) {
    return (b - a) / 2.0 * f((a + b) / 2.0);
}

Rezultat restTriunghi(Functie f, double a, double b) {
    double L = b - a;
    Rezultat r;
    r.valoare = metTriunghi(f, a, b);
    r.rest = -(L * L * L / 24.0) * deriv2_mid(f, a, b);
    r.margine = (L * L * L / 24.0) * deriv2_max(f, a, b);
    r.total = r.valoare + r.rest;
    return r;
}

double metDreptunghi(Functie f, double a, double b) {
    return (b - a) * f((a + b) / 2.0);
}

Rezultat restDreptunghi(Functie f, double a, double b) {
    double L = b - a;
    Rezultat r;
    r.valoare = metDreptunghi(f, a, b);
    r.rest = (L * L * L / 24.0) * deriv2_mid(f, a, b);
    r.margine = (L * L * L / 24.0) * deriv2_max(f, a, b);
    r.total = r.valoare + r.rest;
    return r;
}

double metNCDeschis(Functie f, double a, double b) {
    double x1 = (2.0 * a + b) / 3.0;
    double x2 = (a + 2.0 * b) / 3.0;
    return (b - a) / 2.0 * (f(x1) + f(x2));
}

Rezultat restNCDeschis(Functie f, double a, double b) {
    double L = b - a;
    Rezultat r;
    r.valoare = metNCDeschis(f, a, b);
    r.rest = (L * L * L / 36.0) * deriv2_mid(f, a, b);
    r.margine = (L * L * L / 36.0) * deriv2_max(f, a, b);
    r.total = r.valoare + r.rest;
    return r;
}

double metNCInchis(Functie f, double a, double b) {
    double x1 = (3.0 * a + b) / 4.0;
    double m = (a + b) / 2.0;
    double x2 = (a + 3.0 * b) / 4.0;
    return (b - a) / 3.0 * (2.0 * f(x1) - f(m) + 2.0 * f(x2));
}

Rezultat restNCInchis(Functie f, double a, double b) {
    double L = b - a;
    Rezultat r;
    r.valoare = metNCInchis(f, a, b);
    r.rest = (7.0 * pow(L, 5) / 23040.0) * deriv4_mid(f, a, b);
    r.margine = (7.0 * pow(L, 5) / 23040.0) * deriv4_max(f, a, b);
    r.total = r.valoare + r.rest;
    return r;
}

double metNCRepetata(Functie f, double a, double b, int n) {
    double h = (b - a) / n;
    double suma = f(a) + f(b);
    for (int i = 1; i < n; ++i)
        suma += 2.0 * f(a + i * h);
    return h / 2.0 * suma;
}

Rezultat restNCRepetata(Functie f, double a, double b, int n) {
    double L = b - a;
    double h = L / n;
    Rezultat r;
    r.valoare = metNCRepetata(f, a, b, n);
    r.rest = -(L * h * h / 12.0) * deriv2_mid(f, a, b);
    r.margine = (L * h * h / 12.0) * deriv2_max(f, a, b);
    r.total = r.valoare + r.rest;
    return r;
}

double metSimpsonRepetata(Functie f, double a, double b, int n) {
    if (n % 2 != 0) 
        n++;
    double h = (b - a) / n;
    double suma = f(a) + f(b);
    for (int i = 1; i < n; ++i) {
        double x = a + i * h;
        suma += (i % 2 == 0) ? 2.0 * f(x) : 4.0 * f(x);
    }
    return h / 3.0 * suma;
}

Rezultat restSimpsonRepetata(Functie f, double a, double b, int n) {
    if (n % 2 != 0) n++;
    double L = b - a;
    double h = L / n;
    Rezultat r;
    r.valoare = metSimpsonRepetata(f, a, b, n);
    r.rest = -(L * pow(h, 4) / 180.0) * deriv4_mid(f, a, b);
    r.margine = (L * pow(h, 4) / 180.0) * deriv4_max(f, a, b);
    r.total = r.valoare + r.rest;
    return r;
}
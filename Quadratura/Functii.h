#pragma once
#include "metode.h"

// ── Derivate numerice ─────────────────────────────────────────
double deriv2_mid(Functie f, double a, double b);
double deriv4_mid(Functie f, double a, double b);
double deriv2_max(Functie f, double a, double b, int n = 1000);
double deriv4_max(Functie f, double a, double b, int n = 1000);

// ── 1. Metoda Trapezului  (m=1) ───────────────────────────────
//    I[f] = (b-a)/2 * [f(a) + f(b)]
//    R[f] = -(b-a)^3/12 * f''(psi)
double metTrapez(Functie f, double a, double b);
Rezultat restTrapez(Functie f, double a, double b);

// ── 2. Metoda Simpson  (m=2) ──────────────────────────────────
//    I[f] = (b-a)/6 * [f(a) + 4*f((a+b)/2) + f(b)]
//    R[f] = -(b-a)^5/2880 * f^(4)(psi)
double metSimpson(Functie f, double a, double b);
Rezultat restSimpson(Functie f, double a, double b);

// ── 3. Metoda Newton-Simpson  (m=3) ──────────────────────────
//    I[f] = (b-a)/8 * [f(a) + 3f(x1) + 3f(x2) + f(b)]
//    x1=(2a+b)/3,  x2=(a+2b)/3
//    R[f] = -(b-a)^5/6480 * f^(4)(psi)
double metNewtonSimpson(Functie f, double a, double b);
Rezultat restNewtonSimpson(Functie f, double a, double b);

// ── 4. Quadratura Triunghi ────────────────────────────────────
//    I[f] = (b-a)/2 * f((a+b)/2)   [quadratura tip triunghi]
//    R[f] = -(b-a)^3/24 * f''(psi)
double metTriunghi(Functie f, double a, double b);
Rezultat restTriunghi(Functie f, double a, double b);

// ── 5. Quadratura Dreptunghi (punct mijloc) ───────────────────
//    I[f] = (b-a) * f((a+b)/2)
//    R[f] = (b-a)^3/24 * f''(psi)
double metDreptunghi(Functie f, double a, double b);
Rezultat restDreptunghi(Functie f, double a, double b);

// ── 6. Newton-Cotes tip deschis  (m=3) ───────────────────────
//    I[f] = (b-a)/2 * [f((2a+b)/3) + f((a+2b)/3)]
//    R[f] = (b-a)^3/36 * f''(psi)
double metNCDeschis(Functie f, double a, double b);
Rezultat restNCDeschis(Functie f, double a, double b);

// ── 7. Newton-Cotes tip inchis  (m=4) ────────────────────────
//    I[f] = (b-a)/3 * [2f(x1) - f(m) + 2f(x2)]
//    x1=(3a+b)/4,  m=(a+b)/2,  x2=(a+3b)/4
//    R[f] = 7(b-a)^5/23040 * f^(4)(psi)
double metNCInchis(Functie f, double a, double b);
Rezultat restNCInchis(Functie f, double a, double b);

// ── 8. Formula repetata Newton-Cotes (Trapez compus) ─────────
//    Imparte [a,b] in n subintervale, aplica Trapez pe fiecare
//    I[f] = h/2 * [f(a) + 2*sum(f(xi)) + f(b)],  h=(b-a)/n
//    R[f] = -(b-a)*h^2/12 * f''(psi)
double metNCRepetata(Functie f, double a, double b, int n);
Rezultat restNCRepetata(Functie f, double a, double b, int n);

// ── 9. Metoda repetata Simpson (Simpson compus) ───────────────
//    Imparte [a,b] in n subintervale (n par), aplica Simpson
//    I[f] = h/3 * [f(a) + 4*sum_impar + 2*sum_par + f(b)]
//    R[f] = -(b-a)*h^4/180 * f^(4)(psi)
double metSimpsonRepetata(Functie f, double a, double b, int n);
Rezultat restSimpsonRepetata(Functie f, double a, double b, int n);
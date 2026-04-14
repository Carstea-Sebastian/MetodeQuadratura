#pragma once
#include "metode.h"

double deriv2_mid(Functie f, double a, double b);
double deriv4_mid(Functie f, double a, double b);
double deriv2_max(Functie f, double a, double b, int n = 1000);
double deriv4_max(Functie f, double a, double b, int n = 1000);
double metTrapez(Functie f, double a, double b);
Rezultat restTrapez(Functie f, double a, double b);
double metSimpson(Functie f, double a, double b);
Rezultat restSimpson(Functie f, double a, double b);
double metNewtonSimpson(Functie f, double a, double b);
Rezultat restNewtonSimpson(Functie f, double a, double b);
double metTriunghi(Functie f, double a, double b);
Rezultat restTriunghi(Functie f, double a, double b);
double metDreptunghi(Functie f, double a, double b);
Rezultat restDreptunghi(Functie f, double a, double b);
double metNCDeschis(Functie f, double a, double b);
Rezultat restNCDeschis(Functie f, double a, double b);
double metNCInchis(Functie f, double a, double b);
Rezultat restNCInchis(Functie f, double a, double b);
double metNCRepetata(Functie f, double a, double b, int n);
Rezultat restNCRepetata(Functie f, double a, double b, int n);
double metSimpsonRepetata(Functie f, double a, double b, int n);
Rezultat restSimpsonRepetata(Functie f, double a, double b, int n);
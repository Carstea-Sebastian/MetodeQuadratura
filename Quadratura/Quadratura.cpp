#include <iostream>
#include <iomanip>
#include <cmath>
#include "Functii.h"
using namespace std;

double f(double x) {
    return sin(x);
}

void afiseaza(const char* nume, Rezultat r) {
    cout << "   [" << nume << "]\n";
    cout << "     I[f]     = " << r.valoare << "\n";
    cout << "     R[f]     = " << r.rest << "\n";
    cout << "     |R| <=     " << r.margine << "\n";
    cout << "     I + R    = " << r.total << "\n\n";
}

int main() {
    double a, b;
    int optiune, n;

    cout << "=== Metode de integrare numerica ===\n\n";
    cout << "Introduceti a: ";  cin >> a;
    cout << "Introduceti b: ";  cin >> b;

    cout << "\n--- Meniu ---\n";
    cout << "1.  Metoda Trapezului\n";
    cout << "2.  Metoda Simpson\n";
    cout << "3.  Metoda Newton-Simpson\n";
    cout << "4.  Quadratura Triunghi\n";
    cout << "5.  Quadratura Dreptunghi\n";
    cout << "6.  Newton-Cotes tip deschis  (m=3)\n";
    cout << "7.  Newton-Cotes tip inchis   (m=4)\n";
    cout << "8.  Formula repetata Newton-Cotes\n";
    cout << "9.  Metoda repetata Simpson\n";
    cout << "10. Toate rezultatele\n";
    cout << "Alegeti optiunea: ";
    cin >> optiune;

    cout << fixed << setprecision(8);
    cout << "\n--- Rezultate ---\n\n";

    switch (optiune) {

    case 1:
        afiseaza("Trapez", restTrapez(f, a, b));
        break;

    case 2:
        afiseaza("Simpson", restSimpson(f, a, b));
        break;

    case 3:
        afiseaza("Newton-Simpson", restNewtonSimpson(f, a, b));
        break;

    case 4:
        afiseaza("Quadratura Triunghi", restTriunghi(f, a, b));
        break;

    case 5:
        afiseaza("Quadratura Dreptunghi", restDreptunghi(f, a, b));
        break;

    case 6:
        afiseaza("Newton-Cotes deschis (m=3)", restNCDeschis(f, a, b));
        break;

    case 7:
        afiseaza("Newton-Cotes inchis (m=4)", restNCInchis(f, a, b));
        break;

    case 8:
        cout << "Introduceti numarul de subintervale n: ";
        cin >> n;
        afiseaza("Formula repetata Newton-Cotes", restNCRepetata(f, a, b, n));
        break;

    case 9:
        cout << "Introduceti numarul de subintervale n (par): ";
        cin >> n;
        afiseaza("Metoda repetata Simpson", restSimpsonRepetata(f, a, b, n));
        break;

    case 10:
        cout << "Introduceti numarul de subintervale n pentru metodele repetate: ";
        cin >> n;
        afiseaza("Trapez", restTrapez(f, a, b));
        afiseaza("Simpson", restSimpson(f, a, b));
        afiseaza("Newton-Simpson", restNewtonSimpson(f, a, b));
        afiseaza("Triunghi", restTriunghi(f, a, b));
        afiseaza("Dreptunghi", restDreptunghi(f, a, b));
        afiseaza("NC deschis (m=3)", restNCDeschis(f, a, b));
        afiseaza("NC inchis  (m=4)", restNCInchis(f, a, b));
        afiseaza("NC repetata (n subint.)", restNCRepetata(f, a, b, n));
        afiseaza("Simpson repetata (n subint.)", restSimpsonRepetata(f, a, b, n));
        break;

    default:
        cout << "Optiune invalida!\n";
        break;
    }

    return 0;
}
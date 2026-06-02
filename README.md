# Metode de Integrare Numerica — Varianta cu Estimarea Erorii

Implementare in C++ a principalelor metode de cuadratura numerica cu calculul **termenului rest** si al **marginii superioare** a erorii. Organizata in 4 fisiere: `struct.h`, `Functii.h`, `Functii.cpp`, `main.cpp`.

## Metode implementate

| # | Metoda | Formula rest |
|---|--------|-------------|
| 1 | Trapezului (m=1) | `-(b-a)^3/12 * f''(psi)` |
| 2 | Simpson (m=2) | `-(b-a)^5/2880 * f^(4)(psi)` |
| 3 | Newton-Simpson (m=3) | `-(b-a)^5/6480 * f^(4)(psi)` |
| 4 | Quadratura Triunghi | `-(b-a)^3/24 * f''(psi)` |
| 5 | Quadratura Dreptunghi | `+(b-a)^3/24 * f''(psi)` |
| 6 | Newton-Cotes deschis (m=3) | `+(b-a)^3/36 * f''(psi)` |
| 7 | Newton-Cotes inchis (m=4) | `+7(b-a)^5/23040 * f^(4)(psi)` |
| 8 | Formula repetata Newton-Cotes | `-(b-a)*h^2/12 * f''(psi)` |
| 9 | Metoda repetata Simpson | `-(b-a)*h^4/180 * f^(4)(psi)` |

## Structura proiectului

```
struct.h      — tipul Functie + struct Rezultat { valoare, rest, margine, total }
Functii.h     — declaratiile metodelor met* si rest*
Functii.cpp   — implementari + derivate numerice (deriv2_mid/max, deriv4_mid/max)
main.cpp      — citire a, b, meniu interactiv, switch-case
```

## Struct Rezultat

Fiecare functie `rest*` returneaza:

```cpp
struct Rezultat {
    double valoare;   // cuadratura I[f]
    double rest;      // R[f] estimat cu semn
    double margine;   // |R[f]| <= margine  (garantie superioara)
    double total;     // valoare + rest  (aproximatie imbunatatita)
};
```

## Derivate numerice

Termenul rest si margine sunt estimate prin diferente finite:
- `deriv2_mid` — f''(xi) in mijlocul intervalului (pentru rest cu semn)
- `deriv2_max` — max|f''| pe tot intervalul (pentru margine)
- `deriv4_mid` — f^(4)(xi) in mijlocul intervalului
- `deriv4_max` — max|f^(4)| pe tot intervalul

## Compilare si rulare

```bash
g++ -std=c++17 -o integrare main.cpp Functii.cpp
./integrare
```

## Utilizare

La rulare se introduc `a` si `b`, apoi se alege metoda din meniu.
Fiecare metoda afiseaza:
```
I[f]     = ...   (valoarea integralei)
R[f]     = ...   (termenul rest estimat)
|R| <=   = ...   (margine superioara a erorii)
I + R    = ...   (rezultat corectat)
```

Functia de integrat se defineste in `main.cpp`:
```cpp
double f(double x) {
    return sin(x);  // modifica dupa nevoie
}
```

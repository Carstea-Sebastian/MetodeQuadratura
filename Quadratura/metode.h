#pragma once
#include <functional>

using namespace std;

using Functie = function<double(double)>;

struct Rezultat {
    double valoare;  
    double rest;  
    double margine;   
    double total;
};
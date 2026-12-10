#pragma once
#include <vector>
#include "csr.h"

typedef std::vector<double> Vetor;

// Conta os produtos matriz-vetor e o tempo gasto neles.
struct Contador {
    int    produtos = 0;
    double segundos = 0.0;
};

double produto_interno(const Vetor &x, const Vetor &y);
double norma2(const Vetor &x);
void   axpy(double alfa, const Vetor &x, Vetor &y);      // y = y + alfa*x
void   escalar(double alfa, Vetor &x);                   // x = alfa*x
void multiplicar(const CSR *A, const Vetor &x, Vetor &y, Contador &c, double sigma = 0.0);
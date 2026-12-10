// Método da potência, potência inversa e Lanczos.
#pragma once
#include <vector>

#include "vetores.hpp"

struct AutoPar {
    double valor = 0.0;
    Vetor  x;                  // autovetor com norma 1
    double residuo = -1.0;     // ||A x - valor*x|| / |valor|
};

struct ResultadoAuto {
    std::vector<AutoPar> pares;
    int iteracoes = 0;             // externas (ou passos de Lanczos)
    int iteracoes_internas = 0;    // soma das iterações do GC/GMRES
    Contador cont;                 // todos os produtos, inclusive os internos
    bool convergiu = false;
};

Vetor vetor_aleatorio(int m, unsigned semente);

ResultadoAuto potencia(const CSR *A, const Vetor &x0, double tol, int kmax);

ResultadoAuto potencia_inversa(const CSR *A, const Vetor &x0, double sigma, double tau,
                               double tol, int kmax, bool usar_gc);

// nev autovalores: os maiores (maiores = true) ou os menores.
ResultadoAuto lanczos(const CSR *A, const Vetor &x0, int nev, bool maiores, double tol, int kmax);
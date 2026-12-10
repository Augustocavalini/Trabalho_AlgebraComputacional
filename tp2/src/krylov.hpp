// GC, GMRES(l) e BiCGSTAB, todos com a mesma interface.
#pragma once
#include <string>
#include <vector>

#include "precond.hpp"
#include "vetores.hpp"

struct Opcoes {
    double tol      = 1e-8;
    int    kmax     = 20000;
    int    reinicio = 30;      // o "l" do GMRES
    double sigma    = 0.0;     // resolve (A - sigma*I) x = b; usado na Etapa 9
};

struct Resultado {
    Vetor x;                          // solução aproximada
    std::vector<double> historico;    // ||r_k|| / ||b||, um valor por iteração
    int iteracoes = 0;
    Contador cont;                    // produtos matriz-vetor e tempo neles
    int vetores = 0;                  // quantos vetores de tamanho m o método guarda
    bool convergiu = false;
    std::string motivo = "não implementado";
};

Resultado gc(const CSR *A, const Vetor &b, const Vetor &x0, const Precond &M, const Opcoes &op);
Resultado gmres(const CSR *A, const Vetor &b, const Vetor &x0, const Precond &M, const Opcoes &op);
Resultado bicgstab(const CSR *A, const Vetor &b, const Vetor &x0, const Precond &M, const Opcoes &op);

// Chama um dos três pelo nome: "gc", "gmres" ou "bicgstab".
Resultado resolver(const std::string &metodo, const CSR *A, const Vetor &b, const Vetor &x0,
                   const Precond &M, const Opcoes &op);

// ||b - (A - sigma*I) x|| / ||b||
double residuo_verdadeiro(const CSR *A, const Vetor &b, const Vetor &x, double sigma = 0.0);
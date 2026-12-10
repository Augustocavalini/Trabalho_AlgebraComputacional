#pragma once
#include "vetores.hpp"

enum class TipoPrecond { Nenhum, Jacobi };

struct Precond {
    TipoPrecond tipo = TipoPrecond::Nenhum;
    Vetor inv_diag;                          // 1/a_ii, só no Jacobi
};

Precond criar_precond(const CSR *A, TipoPrecond tipo, double sigma = 0.0);
void aplicar_precond(const Precond &M, const Vetor &r, Vetor &z);      // z = M^(-1) r
const char *nome_precond(TipoPrecond tipo);
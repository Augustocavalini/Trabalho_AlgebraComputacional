#include "precond.hpp"

#include <cstdio>

Precond criar_precond(const CSR *A, TipoPrecond tipo, double sigma)
{
    Precond M;
    M.tipo = tipo;
    if (tipo == TipoPrecond::Nenhum) return M;       // M = I: nada a guardar

    for (int i = 0; i < A->m; i++) {
        double aii = 0.0;                            // procura a_ii na linha i
        for (int p = A->rowptr[i]; p < A->rowptr[i + 1]; p++) {
            if (A->colind[p] == i) aii = A->val[p];
        }
        aii -= sigma;                                // diagonal de A - sigma*I
        if (aii == 0.0) {
            fprintf(stderr, "Jacobi: diagonal nula na linha %d; usando 1\n", i);
            aii = 1.0;
        }
        M.inv_diag.push_back(1.0 / aii);
    }
    return M;
}

void aplicar_precond(const Precond &M, const Vetor &r, Vetor &z)
{
    if (M.tipo == TipoPrecond::Nenhum) {
        z = r;
        return;
    }
    for (size_t i = 0; i < r.size(); i++) {
        z[i] = r[i] * M.inv_diag[i];
    }
}

const char *nome_precond(TipoPrecond tipo)
{
    return tipo == TipoPrecond::Jacobi ? "jacobi" : "nenhum";
}
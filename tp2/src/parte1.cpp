// Parte 1: monta e caracteriza as matrizes.
// Uso: ./build/parte1 [arquivo1.mtx arquivo2.mtx ...]
#include <cstdio>
#include <string>

#include "csr.h"
#include "modelos.hpp"

// Imprime uma linha da matriz, para conferir a montagem à mão.
static void imprimir_linha(const CSR *A, int i)
{
    printf("linha %d:", i);
    for (int p = A->rowptr[i]; p < A->rowptr[i + 1]; p++) {
        printf("  (col %d: %g)", A->colind[p], A->val[p]);
    }
    printf("\n");
}

bool tem_diagonal_nula(const CSR *A)
{
    for (int i = 0; i < A->m; i++) {
        bool encontrado = false;
        for (int p = A->rowptr[i]; p < A->rowptr[i + 1]; p++) {
            if (A->colind[p] == i) {
                encontrado = true;
                if (A->val[p] == 0.0) return true;
                break;
            }
        }
        if (!encontrado) return true;
    }
    return false;
}

bool eh_simetrica(const CSR *A)
{
    if (A->m != A->n) 
    {
        return false;
    }
    for (int i = 0; i < A->m; i++) {
        for (int p = A->rowptr[i]; p < A->rowptr[i + 1]; p++) {
            int j = A->colind[p];
            double v = A->val[p];
            bool encontrado = false;
            for (int q = A->rowptr[j]; q < A->rowptr[j + 1]; q++) {
                if (A->colind[q] == i) {
                    encontrado = true;
                    if (A->val[q] != v) return false;
                    break;
                }
            }
            if (!encontrado) return false;
        }
    }
    return true;
}

// Escreve uma linha da tabela no CSV.
static void caracterizar(FILE *csv, const std::string &nome, const CSR *A)
{
    // SUA VEZ (seção 4.5): descubra se é simétrica e se a diagonal tem zeros.
    int simetrica = int(eh_simetrica(A));  // 1 = sim, 0 = não
    int diag_nula = int(tem_diagonal_nula(A));    // 1 = sim, 0 = não

    fprintf(csv, "%s,%d,%d,%.2f,%d,%d\n", nome.c_str(), A->m, A->nnz,
            (double)A->nnz / A->m, simetrica, diag_nula);
}

int main(int argc, char **argv)
{
    // 1) Validação com N = 4 (seção 4.4)
    CSR *pequena = montar_poisson(4);
    if (pequena == NULL) {
        printf("montar_poisson ainda não foi implementada (src/modelos.cpp).\n");
        return 1;
    }
    if (csr_check(pequena) != 0) return 1;
    printf("Poisson, N = 4: ");
    imprimir_linha(pequena, 5);
    csr_free(pequena);

    CSR *conv = montar_conveccao(4, 20.0);
    if (csr_check(conv) != 0) return 1;
    printf("Convecção, N = 4: ");
    imprimir_linha(conv, 5);
    csr_free(conv);

    // 2) Tabela
    FILE *csv = fopen("results/parte1.csv", "w");
    if (csv == NULL) { printf("não consegui criar results/parte1.csv\n"); return 1; }
    fprintf(csv, "matriz,m,nnz,nnz_por_linha,simetrica,diag_nula\n");

    for (int N : {32, 64, 128, 256}) {
        CSR *P = montar_poisson(N);
        CSR *C = montar_conveccao(N, 20.0);
        if (csr_check(P) != 0 || csr_check(C) != 0) return 1;
        caracterizar(csv, "poisson_N" + std::to_string(N), P);
        caracterizar(csv, "conveccao_N" + std::to_string(N), C);
        csr_free(P);
        csr_free(C);
    }
    for (int a = 1; a < argc; a++) {              // argv[1..] são os .mtx
        CSR *A = csr_read_mtx(argv[a]);
        if (A == NULL || csr_check(A) != 0) return 1;
        caracterizar(csv, argv[a], A);
        csr_free(A);
    }
    fclose(csv);
    printf("Tabela gravada em results/parte1.csv\n");
    return 0;
}
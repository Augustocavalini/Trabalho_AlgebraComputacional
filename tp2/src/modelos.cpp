#include "modelos.hpp"

#include <cmath>
#include <cstddef>
#include <algorithm> 
#include <cstdio>

CSR *montar_conveccao(int N, double gamma)
{
    int m = N * N;
    int nnz = 5 * m - 4 * N;   // cada linha tem 5 coeficientes, exceto as linhas da borda, que têm 3 ou 4
    CSR *A = csr_alloc(m, m, nnz);
    double h = 1.0/(N + 1);
    double beta = gamma*h/2;

    int p = 0;
    for (int j = 0; j < N; j++) {          // j por fora
        for (int i = 0; i < N; i++) {      // i por dentro
            int k = j*N + i;               // k sai 0, 1, 2, ..., m-1
            A->rowptr[k] = p;

            if (j > 0) {
                A->colind[p] = k - N;
                A->val[p++] = -(1 + beta)/(h * h);
            }
            if (i > 0) {
                A->colind[p] = k - 1;
                A->val[p++] = -(1 + beta)/(h * h);
            }

            A->colind[p] = k;
            A->val[p++] = 4.0/(h * h);

            if (i < N - 1) {
                A->colind[p] = k + 1;
                A->val[p++] = -(1 - beta)/(h * h);
            }
            if (j < N - 1) {
                A->colind[p] = k + N;
                A->val[p++] = -(1 - beta)/(h * h);
            }
        }
    }
    A->rowptr[m] = p;
    
    return A;
}

CSR *montar_poisson(int N)
{
    return montar_conveccao(N, 0.0);
}

CSR *montar_escalada(const CSR *A)
{
    // Guarda a diagonal de A.
    std::vector<double> diag(A->m, 0.0);
    for (int i = 0; i < A->m; i++) {
        for (int p = A->rowptr[i]; p < A->rowptr[i + 1]; p++) {
            if (A->colind[p] == i) diag[i] = A->val[p];
        }
        if (diag[i] <= 0.0) {
            fprintf(stderr, "montar_escalada: a_ii <= 0 na linha %d\n", i);
            return NULL;
        }
    }

    // B tem a mesma estrutura de A; só os valores mudam.
    CSR *B = csr_alloc(A->m, A->n, A->nnz);
    if (B == NULL) return NULL;
    for (int i = 0; i <= A->m; i++) B->rowptr[i] = A->rowptr[i];
    for (int i = 0; i < A->m; i++) {
        for (int p = A->rowptr[i]; p < A->rowptr[i + 1]; p++) {
            int j = A->colind[p];
            B->colind[p] = j;
            B->val[p]    = A->val[p] / std::sqrt(diag[i] * diag[j]);
        }
    }
    return B;
}

std::vector<double> autovalores_poisson(int N)
{
    double h = 1.0 / (N + 1);
    std::vector<double> lambda;
    for (int j = 1; j <= N; j++) {
        for (int k = 1; k <= N; k++) {
            double sj = std::sin(j * M_PI * h / 2.0);
            double sk = std::sin(k * M_PI * h / 2.0);
            lambda.push_back(4.0 / (h * h) * (sj * sj + sk * sk));
        }
    }
    std::sort(lambda.begin(), lambda.end());
    return lambda;
}
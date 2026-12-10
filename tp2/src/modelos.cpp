#include "modelos.hpp"

#include <cmath>
#include <cstddef>

CSR *montar_conveccao(int N, double gamma)
{
    int m = N * N;
    int nnz = 5 * m - 4 * N;   // cada linha tem 5 coeficientes, exceto as linhas da borda, que têm 3 ou 4
    CSR *A = csr_alloc(m, m, nnz);
    float h = 1.0/(N + 1);
    float beta = gamma*h/2;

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
    // Poisson é a convecção-difusão sem convecção.
    return montar_conveccao(N, 0.0);
}

CSR *montar_escalada(const CSR *A)
{
    // SUA VEZ (só na Etapa 10).
    (void)A;
    // Implemente a escala da matriz A aqui.
    return NULL;
}
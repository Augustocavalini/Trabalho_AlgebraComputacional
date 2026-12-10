// Parte 8: problemas maiores e comparação com a LAPACK.
// Uso: ./build/parte8 matriz_spd.mtx
#include <lapacke.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "autovalores.hpp"
#include "medicao.hpp"
#include "modelos.hpp"

static const double TOL = 1e-8;
static const unsigned SEMENTE = 42;
static const int REPETICOES = 5;
static const double LIMITE_REPETIR_S = 60.0;   // casos mais lentos que isto rodam uma vez só

// Poisson N = 32: todos os autovalores na forma densa (dsyevd) x Lanczos.
static void espectro_denso()
{
    CSR *A = montar_poisson(32);
    int m = A->m;
    std::vector<double> exatos = autovalores_poisson(32);

    std::vector<double> w(m), tempos;
    for (int rep = 0; rep < REPETICOES; rep++) {
        // A dsyevd sobrescreve a matriz, então ela é remontada em cada repetição.
        std::vector<double> D((size_t)m * m, 0.0);                  // coluna-maior
        for (int i = 0; i < m; i++) {
            for (int p = A->rowptr[i]; p < A->rowptr[i + 1]; p++) {
                D[i + (size_t)A->colind[p] * m] = A->val[p];
            }
        }
        Relogio inicio = agora();
        int info = LAPACKE_dsyevd(LAPACK_COL_MAJOR, 'N', 'L', m, D.data(), m, w.data());
        tempos.push_back(segundos_desde(inicio));
        if (info != 0) { printf("dsyevd falhou: info = %d\n", info); csr_free(A); return; }
    }
    double erro_max = 0.0;
    for (int i = 0; i < m; i++) {
        double erro = std::fabs(w[i] - exatos[i]) / exatos[i];
        if (erro > erro_max) erro_max = erro;
    }
    printf("dsyevd N=32: tempo=%.4f s, maior erro relativo=%.2e\n", mediana(tempos), erro_max);
    FILE *csv = fopen("results/parte8_denso.csv", "w");
    if (csv == NULL) { csr_free(A); return; }
    fprintf(csv, "metodo,autovalores,passos,tempo_s,erro_rel_max\n");
    fprintf(csv, "dsyevd,%d,0,%.6e,%.3e\n", m, mediana(tempos), erro_max);

    Vetor x0 = vetor_aleatorio(m, SEMENTE);
    for (bool maiores : {true, false}) {
        ResultadoAuto r;
        std::vector<double> t;
        for (int rep = 0; rep < REPETICOES; rep++) {
            Relogio inicio = agora();
            r = lanczos(A, x0, 5, maiores, TOL, m);
            t.push_back(segundos_desde(inicio));
        }
        double pior = 0.0;
        for (const AutoPar &par : r.pares) {
            double menor = 1e300;                 // distância ao autovalor exato mais próximo
            for (double l : exatos) menor = std::min(menor, std::fabs(par.valor - l) / l);
            pior = std::max(pior, menor);
        }
        printf("Lanczos 5 %s: tempo=%.4f s, passos=%d, maior erro relativo=%.2e\n",
               maiores ? "maiores" : "menores", mediana(t), r.iteracoes, pior);
        fprintf(csv, "lanczos_%s,5,%d,%.6e,%.3e\n", maiores ? "maiores" : "menores",
                r.iteracoes, mediana(t), pior);
    }
    fclose(csv);
    csr_free(A);
}

// 5 maiores e 5 menores de uma matriz, gravados no CSV.
static void extremos(FILE *csv, const std::string &nome, const CSR *A)
{
    Vetor x0 = vetor_aleatorio(A->m, SEMENTE);
    for (bool maiores : {true, false}) {
        ResultadoAuto r;
        std::vector<double> tempos;
        for (int rep = 0; rep < REPETICOES; rep++) {
            Relogio inicio = agora();
            r = lanczos(A, x0, 5, maiores, TOL, 3000);
            tempos.push_back(segundos_desde(inicio));
            if (tempos.back() > LIMITE_REPETIR_S) break;
        }
        double tempo = mediana(tempos);
        const char *qual = maiores ? "maiores" : "menores";
        for (size_t n = 0; n < r.pares.size(); n++) {
            fprintf(csv, "%s,%s,%zu,%.12e,%.3e,%d,%d,%.6e,%zu,%d\n", nome.c_str(), qual, n + 1,
                    r.pares[n].valor, r.pares[n].residuo, r.iteracoes, r.cont.produtos, tempo,
                    tempos.size(), r.convergiu ? 1 : 0);
        }
        fflush(csv);
        printf("%s %s: passos=%d tempo=%.2f s primeiro=%.6e residuo=%.1e %s\n", nome.c_str(), qual,
               r.iteracoes, tempo, r.pares[0].valor, r.pares[0].residuo,
               r.convergiu ? "" : "(NÃO convergiu)");

        // Se os menores não convergiram, confere lambda_min com a potência inversa.
        if (!maiores && !r.convergiu) {
            ResultadoAuto inv;
            std::vector<double> ti;
            for (int rep = 0; rep < REPETICOES; rep++) {
                Relogio inicio = agora();
                inv = potencia_inversa(A, x0, 0.0, 1e-10, TOL, 200, true);
                ti.push_back(segundos_desde(inicio));
                if (ti.back() > LIMITE_REPETIR_S) break;
            }
            double t = mediana(ti);
            fprintf(csv, "%s,menor_inversa,1,%.12e,%.3e,%d,%d,%.6e,%zu,%d\n", nome.c_str(),
                    inv.pares[0].valor, inv.pares[0].residuo, inv.iteracoes, inv.cont.produtos,
                    t, ti.size(), inv.convergiu ? 1 : 0);
            printf("%s potência inversa: externas=%d GC=%d tempo=%.2f s lambda_min=%.6e residuo=%.1e\n",
                   nome.c_str(), inv.iteracoes, inv.iteracoes_internas, t, inv.pares[0].valor,
                   inv.pares[0].residuo);
        }
    }
}

static void problemas_maiores(const char *arquivo_spd)
{
    FILE *csv = fopen("results/parte8.csv", "w");
    if (csv == NULL) return;
    fprintf(csv, "matriz,extremo,indice,valor,residuo,passos,produtos,tempo_s,repeticoes,convergiu\n");

    CSR *P = montar_poisson(128);
    extremos(csv, "poisson_N128", P);
    csr_free(P);

    CSR *S = csr_read_mtx(arquivo_spd);
    if (S != NULL) {
        extremos(csv, "spd", S);
        csr_free(S);
    }
    fclose(csv);
}

int main(int argc, char **argv)
{
    if (argc < 2) { printf("uso: parte8 matriz_spd.mtx\n"); return 1; }
    espectro_denso();
    problemas_maiores(argv[1]);
    return 0;
}
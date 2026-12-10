// Partes 3 e 4.
// Uso: ./build/experimentos modelos
//      ./build/experimentos reinicio
//      ./build/experimentos matrizes arquivo1.mtx arquivo2.mtx ...
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "krylov.hpp"
#include "medicao.hpp"
#include "modelos.hpp"

static const char *CABECALHO =
    "problema,N,metodo,precond,reinicio,iteracoes,produtos,tempo_s,tempo_por_it_s,"
    "tempo_matvec_s,vetores,residuo,erro_inf,convergiu\n";

// Grava o histórico de um caso, para os gráficos.
static void gravar_historico(const std::string &caminho, const Resultado &r)
{
    FILE *f = fopen(caminho.c_str(), "w");
    if (f == NULL) return;
    fprintf(f, "k,residuo\n");
    for (size_t k = 0; k < r.historico.size(); k++) {
        fprintf(f, "%zu,%.6e\n", k + 1, r.historico[k]);
    }
    fclose(f);
}

// Roda um caso 5 vezes e grava uma linha no CSV.
static Resultado rodar_caso(FILE *csv, const std::string &problema, int N, const CSR *A,
                            const Vetor &b, const std::string &metodo, TipoPrecond tipo,
                            const Opcoes &op, bool solucao_conhecida)
{
    Vetor x0(A->m, 0.0);
    Resultado r;
    std::vector<double> tempos;
    for (int repeticao = 0; repeticao < 5; repeticao++) {
        Relogio inicio = agora();
        Precond M = criar_precond(A, tipo);
        r = resolver(metodo, A, b, x0, M, op);
        tempos.push_back(segundos_desde(inicio));
    }
    double tempo = mediana(tempos);

    // Erro na norma infinito, quando a solução exata é (1, ..., 1). Senão, -1.
    double erro = -1.0;
    if (solucao_conhecida) {
        erro = 0.0;
        for (size_t i = 0; i < r.x.size(); i++) {
            double e = std::fabs(r.x[i] - 1.0);
            if (e > erro || std::isnan(e)) erro = e;
        }
    }

    fprintf(csv, "%s,%d,%s,%s,%d,%d,%d,%.6e,%.6e,%.6e,%d,%.6e,%.6e,%d\n",
            problema.c_str(), N, metodo.c_str(), nome_precond(tipo), op.reinicio,
            r.iteracoes, r.cont.produtos, tempo,
            r.iteracoes > 0 ? tempo / r.iteracoes : 0.0, r.cont.segundos,
            r.vetores, residuo_verdadeiro(A, b, r.x), erro, r.convergiu ? 1 : 0);
    fflush(csv);       // grava já, para não perder tudo se você interromper
    printf("%s N=%d %s %s: %d iterações, %.3f s\n", problema.c_str(), N,
           metodo.c_str(), nome_precond(tipo), r.iteracoes, tempo);
    return r;
}

static void modelos()
{
    FILE *csv = fopen("results/parte3.csv", "w");
    if (csv == NULL) return;
    fputs(CABECALHO, csv);
    for (int N : {32, 64, 128, 256}) {
        for (const std::string problema : {"poisson", "conveccao"}) {
            CSR *A = problema == "poisson" ? montar_poisson(N) : montar_conveccao(N, 20.0);
            Vetor b(A->m, 1.0);
            for (const std::string metodo : {"gc", "gmres", "bicgstab"}) {
                if (metodo == "gc" && problema != "poisson") continue;
                for (TipoPrecond tipo : {TipoPrecond::Nenhum, TipoPrecond::Jacobi}) {
                    Opcoes op;
                    Resultado r = rodar_caso(csv, problema, N, A, b, metodo, tipo, op, false);
                    if (N == 128) {
                        gravar_historico("results/historico/" + problema + "_N128_" + metodo +
                                         "_" + nome_precond(tipo) + ".csv", r);
                    }
                }
            }
            csr_free(A);
        }
    }
    fclose(csv);
}

// Estudo do reinício: GMRES(l) com Jacobi, l = 10, 30 e 100.
static void reinicio()
{
    FILE *csv = fopen("results/reinicio.csv", "w");
    if (csv == NULL) return;
    fputs(CABECALHO, csv);
    for (int N : {64, 128}) {
        for (const std::string problema : {"poisson", "conveccao"}) {
            CSR *A = problema == "poisson" ? montar_poisson(N) : montar_conveccao(N, 20.0);
            Vetor b(A->m, 1.0);
            for (int l : {10, 30, 100}) {
                Opcoes op;
                op.reinicio = l;
                printf("l = %d: ", l);
                rodar_caso(csv, problema, N, A, b, "gmres", TipoPrecond::Jacobi, op, false);
            }
            csr_free(A);
        }
    }
    fclose(csv);
}

// "matrices/wang3.mtx" vira "wang3".
static std::string nome_curto(const std::string &caminho)
{
    size_t barra = caminho.find_last_of('/');
    std::string nome = barra == std::string::npos ? caminho : caminho.substr(barra + 1);
    return nome.substr(0, nome.find_last_of('.'));
}

// Parte 4: as matrizes do repositório, com solução exata (1, ..., 1).
static void matrizes(int quantas, char **arquivos)
{
    FILE *csv = fopen("results/parte4.csv", "w");
    if (csv == NULL) return;
    fputs(CABECALHO, csv);
    for (int a = 0; a < quantas; a++) {
        CSR *A = csr_read_mtx(arquivos[a]);
        if (A == NULL) continue;
        std::string nome = nome_curto(arquivos[a]);
        bool spd = nome == "Pres_Poisson";           // o GC só roda nas matrizes SPD

        Vetor um(A->m, 1.0), b(A->m);
        csr_matvec(A, um.data(), b.data());          // b = A * (1, ..., 1)

        for (const std::string metodo : {"gc", "gmres", "bicgstab"}) {
            if (metodo == "gc" && !spd) continue;
            for (TipoPrecond tipo : {TipoPrecond::Nenhum, TipoPrecond::Jacobi}) {
                Opcoes op;
                Resultado r = rodar_caso(csv, nome, 0, A, b, metodo, tipo, op, true);
                gravar_historico("results/historico/" + nome + "_" + metodo + "_" +
                                 nome_precond(tipo) + ".csv", r);
            }
        }
        csr_free(A);
    }
    fclose(csv);
}

int main(int argc, char **argv)
{
    std::string modo = argc > 1 ? argv[1] : "";
    if (modo == "modelos")       modelos();
    else if (modo == "reinicio") reinicio();
    else if (modo == "matrizes") matrizes(argc - 2, argv + 2);
    else {
        printf("uso: experimentos modelos | reinicio | matrizes arq.mtx ...\n");
        return 1;
    }
    return 0;
}
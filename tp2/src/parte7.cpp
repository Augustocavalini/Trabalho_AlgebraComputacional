// Parte 7: experimentos E1, E2 e E3.
// Uso: ./build/parte7 matriz_spd.mtx
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "autovalores.hpp"
#include "medicao.hpp"
#include "modelos.hpp"

static const double TOL = 1e-8;
static const unsigned SEMENTE = 42;      // o mesmo x0 aleatório em todos os métodos
static const int REPETICOES = 5;         // o tempo é a mediana

// Autovalor exato mais próximo de theta.
static double mais_proximo(const std::vector<double> &exatos, double theta)
{
    double melhor = exatos[0];
    for (double l : exatos) {
        if (std::fabs(l - theta) < std::fabs(melhor - theta)) melhor = l;
    }
    return melhor;
}

// Quantos dos pares encontrados têm o mesmo valor de theta.
static int copias(const ResultadoAuto &r, double theta)
{
    int n = 0;
    for (const AutoPar &p : r.pares) {
        if (std::fabs(p.valor - theta) <= 1e-6 * std::fabs(theta)) n++;
    }
    return n;
}

// Grava uma linha para cada autopar encontrado.
static void gravar_e1(FILE *csv, const char *metodo, int N, const ResultadoAuto &r,
                      double tempo, const std::vector<double> &exatos)
{
    for (size_t n = 0; n < r.pares.size(); n++) {
        double theta = r.pares[n].valor;
        double exato = mais_proximo(exatos, theta);
        fprintf(csv, "%s,%d,%zu,%d,%d,%d,%.6e,%.12e,%.12e,%.3e,%.3e,%d,%d\n",
                metodo, N, n + 1, r.iteracoes, r.iteracoes_internas, r.cont.produtos, tempo,
                theta, exato, std::fabs(theta - exato) / exato, r.pares[n].residuo,
                copias(r, theta), r.convergiu ? 1 : 0);
    }
    fflush(csv);
    printf("N=%d %-16s it=%6d produtos=%6d tempo=%.3f s theta1=%.6f %s\n", N, metodo,
           r.iteracoes, r.cont.produtos, tempo, r.pares.empty() ? 0.0 : r.pares[0].valor,
           r.convergiu ? "" : "(NÃO convergiu)");
}

// E1: espectro conhecido.
static void e1()
{
    printf("--- E1 ---\n");
    FILE *csv = fopen("results/e1.csv", "w");
    if (csv == NULL) return;
    fprintf(csv, "metodo,N,indice,iteracoes,iteracoes_internas,produtos,tempo_s,theta,exato,"
                 "erro_rel,residuo,copias,convergiu\n");
    for (int N : {32, 64}) {
        CSR *A = montar_poisson(N);
        Vetor x0 = vetor_aleatorio(A->m, SEMENTE);
        std::vector<double> exatos = autovalores_poisson(N);

        // nome, função que calcula
        for (int caso = 0; caso < 4; caso++) {
            const char *nome[] = {"potencia", "inversa", "lanczos_maiores", "lanczos_menores"};
            ResultadoAuto r;
            std::vector<double> tempos;
            for (int rep = 0; rep < REPETICOES; rep++) {
                Relogio inicio = agora();
                if (caso == 0) r = potencia(A, x0, TOL, 100000);
                if (caso == 1) r = potencia_inversa(A, x0, 0.0, 1e-10, TOL, 1000, true);
                if (caso == 2) r = lanczos(A, x0, 5, true, TOL, 1000);
                if (caso == 3) r = lanczos(A, x0, 5, false, TOL, 1000);
                tempos.push_back(segundos_desde(inicio));
            }
            gravar_e1(csv, nome[caso], N, r, mediana(tempos), exatos);
        }

        // Estimativa teórica de iterações: k = ln(tol) / ln(r)
        double maior = exatos.back(), segundo = maior;
        for (size_t i = exatos.size(); i-- > 0;) {          // segundo maior DISTINTO
            if (maior - exatos[i] > 1e-8 * maior) { segundo = exatos[i]; break; }
        }
        double r_pot = segundo / maior;
        double r_inv = exatos[0] / exatos[1];
        printf("N=%d estimativas: potência k=%.0f (r=%.5f), inversa k=%.0f (r=%.5f)\n", N,
               std::log(TOL) / std::log(r_pot), r_pot, std::log(TOL) / std::log(r_inv), r_inv);
        csr_free(A);
    }
    fclose(csv);
}

// E2: tolerância do resolvedor interno.
static void e2()
{
    printf("--- E2 ---\n");
    FILE *csv = fopen("results/e2.csv", "w");
    if (csv == NULL) return;
    fprintf(csv, "tau,externas,gc_total,produtos,tempo_s,theta,residuo,erro_rel,convergiu\n");
    CSR *A = montar_poisson(64);
    Vetor x0 = vetor_aleatorio(A->m, SEMENTE);
    double exato = autovalores_poisson(64)[0];

    for (double tau : {1e-1, 1e-2, 1e-4, 1e-6, 1e-8, 1e-10}) {
        ResultadoAuto r;
        std::vector<double> tempos;
        for (int rep = 0; rep < REPETICOES; rep++) {
            Relogio inicio = agora();
            r = potencia_inversa(A, x0, 0.0, tau, TOL, 100, true);
            tempos.push_back(segundos_desde(inicio));
        }
        double theta = r.pares[0].valor;
        double erro = std::fabs(theta - exato) / exato;
        fprintf(csv, "%.0e,%d,%d,%d,%.6e,%.12e,%.3e,%.3e,%d\n", tau, r.iteracoes,
                r.iteracoes_internas, r.cont.produtos, mediana(tempos), theta,
                r.pares[0].residuo, erro, r.convergiu ? 1 : 0);
        printf("tau=%.0e externas=%3d GC=%5d residuo=%.2e erro=%.2e %s\n", tau, r.iteracoes,
               r.iteracoes_internas, r.pares[0].residuo, erro, r.convergiu ? "" : "(NÃO convergiu)");
    }
    fclose(csv);
    csr_free(A);
}

// Uma linha do E3: lambda_max, os 5 menores e kappa_2 de A.
static void caso_e3(FILE *csv, const std::string &nome, const char *versao, const CSR *A)
{
    Vetor x0 = vetor_aleatorio(A->m, SEMENTE);
    Relogio inicio = agora();
    ResultadoAuto grande  = lanczos(A, x0, 1, true,  TOL, 3000);
    ResultadoAuto pequeno = lanczos(A, x0, 5, false, TOL, 3000);
    double tempo = segundos_desde(inicio);
    double lmax = grande.pares[0].valor;
    double lmin = pequeno.pares[0].valor;
    double kappa = lmax / lmin;
    bool ok = grande.convergiu && pequeno.convergiu;

    fprintf(csv, "%s,%s,%.12e", nome.c_str(), versao, lmax);
    for (int n = 0; n < 5; n++) fprintf(csv, ",%.12e", pequeno.pares[n].valor);
    fprintf(csv, ",%.6e,%.6e,%d,%d,%.3e,%.6e,%d\n", kappa, std::sqrt(kappa), grande.iteracoes,
            pequeno.iteracoes, pequeno.pares[0].residuo, tempo, ok ? 1 : 0);
    fflush(csv);
    printf("%-14s %-8s lmax=%.6e lmin=%.6e raiz(kappa)=%.1f passos=%d/%d %.1f s %s\n",
           nome.c_str(), versao, lmax, lmin, std::sqrt(kappa), grande.iteracoes,
           pequeno.iteracoes, tempo, ok ? "" : "(NÃO convergiu)");
}

// E3: condicionamento, antes e depois de escalar pela diagonal.
static void e3(const char *arquivo_spd)
{
    printf("--- E3 ---\n");
    FILE *csv = fopen("results/e3.csv", "w");
    if (csv == NULL) return;
    fprintf(csv, "matriz,versao,lmax,l1,l2,l3,l4,l5,kappa,raiz_kappa,passos_max,passos_min,"
                 "residuo_lmin,tempo_s,convergiu\n");

    std::vector<std::string> nomes = {"poisson_N32", "poisson_N64", "spd"};
    for (const std::string &nome : nomes) {
        CSR *A = nome == "poisson_N32" ? montar_poisson(32)
               : nome == "poisson_N64" ? montar_poisson(64)
               : csr_read_mtx(arquivo_spd);
        if (A == NULL) continue;
        CSR *B = montar_escalada(A);
        caso_e3(csv, nome, "A", A);
        if (B != NULL) caso_e3(csv, nome, "escalada", B);
        csr_free(A);
        csr_free(B);
    }
    fclose(csv);
}

int main(int argc, char **argv)
{
    if (argc < 2) { printf("uso: parte7 matriz_spd.mtx\n"); return 1; }
    e1();
    e2();
    e3(argv[1]);
    return 0;
}
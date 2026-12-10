#include "autovalores.hpp"

#include <lapacke.h>

#include <cmath>
#include <random>

#include "krylov.hpp"

// Pronta: mesma semente, mesmo vetor, em qualquer método.
Vetor vetor_aleatorio(int m, unsigned semente)
{
    std::mt19937 gerador(semente);
    std::uniform_real_distribution<double> dist(-1.0, 1.0);
    Vetor v(m);
    for (int i = 0; i < m; i++) v[i] = dist(gerador);
    return v;
}

// theta = x^T A x e resíduo ||A x - theta x|| / |theta|, para ||x|| = 1.
// Recebe y = A x já calculado, para não gastar outro produto.
static void rayleigh(const Vetor &x, const Vetor &y, double &theta, double &residuo)
{
    theta = produto_interno(x, y);
    Vetor d = y;
    axpy(-theta, x, d);                              // d = A x - theta x
    residuo = norma2(d) / std::fabs(theta);
}

static void normalizar(Vetor &x)
{
    escalar(1.0 / norma2(x), x);
}

// Guarda o autopar final no resultado.
static void guardar(ResultadoAuto &res, double valor, const Vetor &x, double residuo)
{
    AutoPar par;
    par.valor = valor;
    par.x = x;
    par.residuo = residuo;
    res.pares.push_back(par);
}

ResultadoAuto potencia(const CSR *A, const Vetor &x0, double tol, int kmax)
{
    ResultadoAuto res;
    Vetor x = x0, y(A->m);
    normalizar(x);
    double theta = 0.0, residuo = 0.0;

    for (int k = 1; k <= kmax; k++) {
        multiplicar(A, x, y, res.cont);              // y = A x
        rayleigh(x, y, theta, residuo);
        res.iteracoes = k;
        if (residuo < tol) { res.convergiu = true; break; }
        x = y;
        normalizar(x);
    }
    guardar(res, theta, x, residuo);
    return res;
}

ResultadoAuto potencia_inversa(const CSR *A, const Vetor &x0, double sigma, double tau,
                               double tol, int kmax, bool usar_gc)
{
    ResultadoAuto res;
    Vetor x = x0, y(A->m), zero(A->m, 0.0);
    normalizar(x);
    double theta = 0.0, residuo = 0.0;

    // O resolvedor interno resolve (A - sigma I) z = x com tolerância tau.
    Opcoes op;
    op.tol = tau;
    op.sigma = sigma;
    Precond M = criar_precond(A, TipoPrecond::Jacobi, sigma);

    for (int k = 1; k <= kmax; k++) {
        Resultado r = usar_gc ? gc(A, x, zero, M, op) : gmres(A, x, zero, M, op);
        res.iteracoes_internas += r.iteracoes;
        res.cont.produtos += r.cont.produtos;
        res.cont.segundos += r.cont.segundos;

        x = r.x;
        normalizar(x);
        multiplicar(A, x, y, res.cont);              // y = A x (com A, sem o deslocamento)
        rayleigh(x, y, theta, residuo);
        res.iteracoes = k;
        if (residuo < tol) { res.convergiu = true; break; }
    }
    guardar(res, theta, x, residuo);
    return res;
}

ResultadoAuto lanczos(const CSR *A, const Vetor &x0, int nev, bool maiores, double tol, int kmax)
{
    ResultadoAuto res;
    int m = A->m;
    if (kmax > m) kmax = m;

    std::vector<Vetor> V;                    // a base inteira é guardada
    std::vector<double> alfa, beta;          // diagonal e subdiagonal de T
    Vetor v = x0, w(m);
    normalizar(v);
    V.push_back(v);

    std::vector<double> d, e, Z;             // saída da dstev
    int j = 0;
    int proximo_teste = nev;                 // passo em que a dstev será chamada
    for (j = 1; j <= kmax; j++) {
        multiplicar(A, V[j - 1], w, res.cont);                  // w = A v_j
        if (j > 1) axpy(-beta[j - 2], V[j - 2], w);             // w = w - beta_{j-1} v_{j-1}
        double a = produto_interno(V[j - 1], w);
        alfa.push_back(a);
        axpy(-a, V[j - 1], w);                                  // w = w - alfa_j v_j
        for (int i = 0; i < j; i++) {                           // reortogonalização completa
            axpy(-produto_interno(V[i], w), V[i], w);
        }
        double b = norma2(w);
        beta.push_back(b);

        // A dstev é cara quando T é grande: até 200 passos ela é chamada em todos;
        // depois, o intervalo cresce junto com j (a cada j/10 passos).
        bool testar = j >= nev && (j >= proximo_teste || j == kmax || b == 0.0);
        if (testar) {
            proximo_teste = j + (j < 200 ? 1 : j / 10);
            d = alfa;                                           // cópias: a dstev sobrescreve
            e = beta;
            Z.assign((size_t)j * j, 0.0);
            int info = LAPACKE_dstev(LAPACK_COL_MAJOR, 'V', j, d.data(), e.data(), Z.data(), j);
            if (info != 0) break;

            // Estimativa do resíduo: beta_j * |último elemento de s_i| / |theta_i|
            bool todos = true;
            for (int n = 0; n < nev; n++) {
                int i = maiores ? j - 1 - n : n;                // d está em ordem crescente
                double estimativa = b * std::fabs(Z[(j - 1) + (size_t)i * j]) / std::fabs(d[i]);
                if (estimativa >= tol) todos = false;
            }
            if (todos) { res.convergiu = true; break; }
        }
        if (b == 0.0 || j == kmax) break;
        v = w;
        escalar(1.0 / b, v);
        V.push_back(v);                                         // v_{j+1}
    }

    res.iteracoes = j;
    int dim = (int)d.size();                 // tamanho da última T resolvida
    Contador nao_conta;                      // a conferência não entra nas contagens
    for (int n = 0; n < nev && n < dim; n++) {
        int i = maiores ? dim - 1 - n : n;
        Vetor y(m, 0.0);                                        // vetor de Ritz y = V s
        for (int l = 0; l < dim; l++) axpy(Z[l + (size_t)i * dim], V[l], y);
        normalizar(y);
        Vetor Ay(m);
        multiplicar(A, y, Ay, nao_conta);
        axpy(-d[i], y, Ay);                                     // resíduo verdadeiro
        guardar(res, d[i], y, norma2(Ay) / std::fabs(d[i]));
    }
    return res;
}
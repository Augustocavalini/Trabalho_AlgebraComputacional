#include "krylov.hpp"

#include <cmath>

Resultado gc(const CSR *A, const Vetor &b, const Vetor &x0, const Precond &M, const Opcoes &op)
{
    int m = A->m;
    Resultado res;
    res.x = x0;
    res.motivo = "kmax";
    // Vetores do método: x, r, z, p, q, e mais a diagonal inversa no Jacobi.
    res.vetores = 5 + (M.tipo == TipoPrecond::Jacobi ? 1 : 0);

    double nb = norma2(b);
    Vetor r(m), z(m), p(m), q(m);

    multiplicar(A, res.x, r, res.cont, op.sigma);    // r = A x0
    escalar(-1.0, r);
    axpy(1.0, b, r);                                 // r = b - A x0
    if (norma2(r) / nb < op.tol) {
        res.convergiu = true;
        res.motivo = "convergiu";
        return res;
    }
    aplicar_precond(M, r, z);                        // z = M^(-1) r
    p = z;
    double rho = produto_interno(r, z);

    for (int k = 1; k <= op.kmax; k++) {
        multiplicar(A, p, q, res.cont, op.sigma);    // q = A p
        double pq = produto_interno(p, q);
        if (pq == 0.0) { res.motivo = "falha"; break; }
        double alfa = rho / pq;
        axpy(alfa, p, res.x);                        // x = x + alfa p
        axpy(-alfa, q, r);                           // r = r - alfa q

        double rel = norma2(r) / nb;
        res.iteracoes = k;
        res.historico.push_back(rel);
        if (rel < op.tol) {
            res.convergiu = true;
            res.motivo = "convergiu";
            break;
        }

        aplicar_precond(M, r, z);
        double rho_novo = produto_interno(r, z);
        if (rho == 0.0) { res.motivo = "falha"; break; }
        double beta = rho_novo / rho;
        rho = rho_novo;
        escalar(beta, p);                            // p = beta p
        axpy(1.0, z, p);                             // p = z + beta p
    }
    return res;
}

// GMRES(l) pré-condicionado à direita: resolve A M^(-1) u = b e depois x = M^(-1) u.
Resultado gmres(const CSR *A, const Vetor &b, const Vetor &x0, const Precond &M, const Opcoes &op)
{
    int m = A->m;
    int l = op.reinicio;
    Resultado res;
    res.x = x0;
    res.motivo = "kmax";
    // l+1 vetores da base, mais x, r, w, z, u, e a diagonal inversa no Jacobi.
    res.vetores = (l + 1) + 5 + (M.tipo == TipoPrecond::Jacobi ? 1 : 0);

    double nb = norma2(b);
    Vetor r(m), w(m), z(m), u(m);
    std::vector<Vetor> V(l + 1, Vetor(m));                                  // base de Arnoldi
    std::vector<std::vector<double>> H(l + 1, std::vector<double>(l, 0.0)); // H[i][j]
    std::vector<double> c(l), s(l), g(l + 1), y(l);                         // Givens e lado direito

    while (res.iteracoes < op.kmax) {                // cada volta é um ciclo
        multiplicar(A, res.x, r, res.cont, op.sigma);
        escalar(-1.0, r);
        axpy(1.0, b, r);                             // r = b - A x
        double beta = norma2(r);
        if (beta / nb < op.tol) {
            res.convergiu = true;
            res.motivo = "convergiu";
            break;
        }
        V[0] = r;
        escalar(1.0 / beta, V[0]);                   // v_1 = r / beta
        for (int i = 0; i <= l; i++) g[i] = 0.0;
        g[0] = beta;

        int dim = 0;                                 // dimensão usada neste ciclo
        bool convergiu = false;
        for (int j = 0; j < l && res.iteracoes < op.kmax; j++) {
            // Arnoldi com Gram-Schmidt modificado
            aplicar_precond(M, V[j], z);             // z = M^(-1) v_j
            multiplicar(A, z, w, res.cont, op.sigma);  // w = A z
            for (int i = 0; i <= j; i++) {
                H[i][j] = produto_interno(w, V[i]);
                axpy(-H[i][j], V[i], w);
            }
            double h_prox = norma2(w);
            H[j + 1][j] = h_prox;
            if (h_prox != 0.0) {
                V[j + 1] = w;
                escalar(1.0 / h_prox, V[j + 1]);
            }

            // Aplica à coluna j as rotações anteriores
            for (int i = 0; i < j; i++) {
                double t = c[i] * H[i][j] + s[i] * H[i + 1][j];
                H[i + 1][j] = -s[i] * H[i][j] + c[i] * H[i + 1][j];
                H[i][j] = t;
            }
            // Nova rotação, que zera H[j+1][j]
            double raio = std::hypot(H[j][j], H[j + 1][j]);
            if (raio == 0.0) { res.motivo = "falha"; break; }
            c[j] = H[j][j] / raio;
            s[j] = H[j + 1][j] / raio;
            H[j][j] = raio;
            H[j + 1][j] = 0.0;
            g[j + 1] = -s[j] * g[j];
            g[j]     =  c[j] * g[j];

            dim = j + 1;
            res.iteracoes++;
            double rel = std::fabs(g[j + 1]) / nb;   // resíduo sem nenhum produto extra
            res.historico.push_back(rel);
            if (rel < op.tol || h_prox == 0.0) {
                convergiu = (rel < op.tol);
                break;
            }
        }

        // Substituição inversa: H(1:dim, 1:dim) y = g(1:dim)
        for (int i = dim - 1; i >= 0; i--) {
            double soma = g[i];
            for (int k = i + 1; k < dim; k++) soma -= H[i][k] * y[k];
            y[i] = soma / H[i][i];
        }
        // x = x + M^(-1) (V y)
        for (int i = 0; i < m; i++) u[i] = 0.0;
        for (int j = 0; j < dim; j++) axpy(y[j], V[j], u);
        aplicar_precond(M, u, z);
        axpy(1.0, z, res.x);

        if (convergiu) {
            res.convergiu = true;
            res.motivo = "convergiu";
            break;
        }
        if (res.motivo == "falha") break;
    }
    return res;
}

// BiCGSTAB pré-condicionado à direita.
Resultado bicgstab(const CSR *A, const Vetor &b, const Vetor &x0, const Precond &M, const Opcoes &op)
{
    int m = A->m;
    Resultado res;
    res.x = x0;
    res.motivo = "kmax";
    // x, r, r_chapeu, p, v, p_chapeu, s, s_chapeu, t, e a diagonal inversa no Jacobi.
    res.vetores = 9 + (M.tipo == TipoPrecond::Jacobi ? 1 : 0);

    double nb = norma2(b);
    Vetor r(m), rc(m), p(m, 0.0), v(m, 0.0), pc(m), s(m), sc(m), t(m);

    multiplicar(A, res.x, r, res.cont, op.sigma);
    escalar(-1.0, r);
    axpy(1.0, b, r);                                 // r = b - A x0
    rc = r;                                          // r chapéu
    if (norma2(r) / nb < op.tol) {
        res.convergiu = true;
        res.motivo = "convergiu";
        return res;
    }
    double rho_ant = 1.0, alfa = 1.0, omega = 1.0;

    for (int k = 1; k <= op.kmax; k++) {
        double rho = produto_interno(rc, r);
        if (rho == 0.0) { res.motivo = "falha"; break; }
        double beta = (rho / rho_ant) * (alfa / omega);
        rho_ant = rho;
        for (int i = 0; i < m; i++) p[i] = r[i] + beta * (p[i] - omega * v[i]);

        aplicar_precond(M, p, pc);                   // p chapéu = M^(-1) p
        multiplicar(A, pc, v, res.cont, op.sigma);   // v = A p chapéu
        double rcv = produto_interno(rc, v);
        if (rcv == 0.0) { res.motivo = "falha"; break; }
        alfa = rho / rcv;
        s = r;
        axpy(-alfa, v, s);                           // s = r - alfa v

        res.iteracoes = k;
        double rel_s = norma2(s) / nb;
        if (rel_s < op.tol) {                        // converge no meio da iteração
            axpy(alfa, pc, res.x);
            res.historico.push_back(rel_s);
            res.convergiu = true;
            res.motivo = "convergiu";
            break;
        }

        aplicar_precond(M, s, sc);                   // s chapéu = M^(-1) s
        multiplicar(A, sc, t, res.cont, op.sigma);   // t = A s chapéu
        double tt = produto_interno(t, t);
        if (tt == 0.0) { res.motivo = "falha"; break; }
        omega = produto_interno(t, s) / tt;
        axpy(alfa, pc, res.x);
        axpy(omega, sc, res.x);                      // x = x + alfa p^ + omega s^
        r = s;
        axpy(-omega, t, r);                          // r = s - omega t

        double rel = norma2(r) / nb;
        res.historico.push_back(rel);
        if (rel < op.tol) {
            res.convergiu = true;
            res.motivo = "convergiu";
            break;
        }
        if (omega == 0.0) { res.motivo = "falha"; break; }
    }
    return res;
}

Resultado resolver(const std::string &metodo, const CSR *A, const Vetor &b, const Vetor &x0,
                   const Precond &M, const Opcoes &op)
{
    if (metodo == "gc")    return gc(A, b, x0, M, op);
    if (metodo == "gmres") return gmres(A, b, x0, M, op);
    return bicgstab(A, b, x0, M, op);
}

double residuo_verdadeiro(const CSR *A, const Vetor &b, const Vetor &x, double sigma)
{
    Contador nao_conta;                 // este produto não entra nas contagens
    Vetor r(b.size());
    multiplicar(A, x, r, nao_conta, sigma);   // r = (A - sigma*I) x
    escalar(-1.0, r);                         // r = -(A - sigma*I) x
    axpy(1.0, b, r);                          // r = b - (A - sigma*I) x
    return norma2(r) / norma2(b);
}
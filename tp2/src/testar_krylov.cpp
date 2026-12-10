// Validação com N = 8: roda os três métodos, com e sem Jacobi.
#include <cstdio>
#include <string>

#include "krylov.hpp"
#include "modelos.hpp"

static void testar(const char *problema, const CSR *A, bool spd)
{
    Vetor b(A->m, 1.0);      // b = (1, ..., 1)
    Vetor x0(A->m, 0.0);     // x0 = 0
    Opcoes op;

    for (const std::string metodo : {"gc", "gmres", "bicgstab"}) {
        if (metodo == "gc" && !spd) continue;      // GC só em matriz SPD
        for (TipoPrecond tipo : {TipoPrecond::Nenhum, TipoPrecond::Jacobi}) {
            Precond M = criar_precond(A, tipo);
            Resultado r = resolver(metodo, A, b, x0, M, op);
            double ultimo = r.historico.empty() ? -1.0 : r.historico.back();
            printf("%-10s %-9s %-7s it=%3d produtos=%3d res_metodo=%.2e res_verdadeiro=%.2e %s\n",
                   problema, metodo.c_str(), nome_precond(tipo), r.iteracoes, r.cont.produtos,
                   ultimo, residuo_verdadeiro(A, b, r.x), r.convergiu ? "ok" : r.motivo.c_str());
        }
    }
}

int main()
{
    CSR *P = montar_poisson(8);
    CSR *C = montar_conveccao(8, 20.0);
    if (P == NULL || C == NULL) {
        printf("Implemente a montagem primeiro (Etapa 4).\n");
        return 1;
    }
    testar("poisson", P, true);
    testar("conveccao", C, false);
    csr_free(P);
    csr_free(C);
    return 0;
}
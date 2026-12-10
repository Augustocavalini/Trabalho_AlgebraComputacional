// Parte 8 (opcional): autovalores com o SLEPc.
// Uso: ./build/parte8_slepc poisson 128          [opções do SLEPc]
//      ./build/parte8_slepc matriz arquivo.mtx   [opções do SLEPc]
#include <slepceps.h>

#include <cstdlib>
#include <string>

#include "csr.h"
#include "medicao.hpp"
#include "modelos.hpp"

int main(int argc, char **argv)
{
    // Todas as execuções são seriais. Estas duas linhas evitam que o MPI trave na inicialização.
    setenv("OMPI_MCA_btl", "self", 0);
    setenv("OMPI_MCA_pml", "ob1", 0);
    PetscCall(SlepcInitialize(&argc, &argv, NULL, NULL));
    if (argc < 3) {
        PetscCall(PetscPrintf(PETSC_COMM_SELF, "uso: parte8_slepc problema arg [opções]\n"));
        PetscCall(SlepcFinalize());
        return 1;
    }
    std::string problema = argv[1];
    CSR *C = problema == "poisson" ? montar_poisson(std::atoi(argv[2])) : csr_read_mtx(argv[2]);
    if (C == NULL) { PetscCall(SlepcFinalize()); return 1; }

    Mat A;
    PetscCall(MatCreateSeqAIJWithArrays(PETSC_COMM_SELF, C->m, C->n,
                                        C->rowptr, C->colind, C->val, &A));
    EPS eps;
    PetscCall(EPSCreate(PETSC_COMM_SELF, &eps));
    PetscCall(EPSSetOperators(eps, A, NULL));
    PetscCall(EPSSetProblemType(eps, EPS_HEP));      // problema simétrico
    PetscCall(EPSSetFromOptions(eps));

    Relogio inicio = agora();
    PetscCall(EPSSolve(eps));
    double tempo = segundos_desde(inicio);

    PetscInt nconv, its;
    PetscCall(EPSGetConverged(eps, &nconv));
    PetscCall(EPSGetIterationNumber(eps, &its));
    PetscCall(PetscPrintf(PETSC_COMM_SELF, "iterações=%d convergidos=%d tempo=%.4f s\n",
                          (int)its, (int)nconv, tempo));
    for (PetscInt i = 0; i < nconv; i++) {
        PetscScalar valor;
        PetscReal erro;
        PetscCall(EPSGetEigenpair(eps, i, &valor, NULL, NULL, NULL));
        PetscCall(EPSComputeError(eps, i, EPS_ERROR_RELATIVE, &erro));
        PetscCall(PetscPrintf(PETSC_COMM_SELF, "  %.12e  erro %.2e\n",
                              (double)PetscRealPart(valor), (double)erro));
    }

    PetscCall(EPSDestroy(&eps));
    PetscCall(MatDestroy(&A));
    csr_free(C);
    PetscCall(SlepcFinalize());
    return 0;
}
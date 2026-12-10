#include <petscksp.h>

#include <cmath>
#include <cstdlib>
#include <string>
#include <vector>

#include "csr.h"
#include "medicao.hpp"
#include "modelos.hpp"

int main(int argc, char **argv)
{
    // Todas as execuções são seriais. Estas duas linhas evitam que o MPI trave na inicialização.
    setenv("OMPI_MCA_btl", "self", 0);
    setenv("OMPI_MCA_pml", "ob1", 0);
    PetscCall(PetscInitialize(&argc, &argv, NULL, NULL));
    if (argc < 3) {
        PetscCall(PetscPrintf(PETSC_COMM_SELF, "uso: parte5_petsc problema arg [opções]\n"));
        PetscCall(PetscFinalize());
        return 1;
    }
    std::string problema = argv[1];
    std::string arg = argv[2];

    CSR *C = NULL;
    if (problema == "poisson")        C = montar_poisson(std::atoi(argv[2]));
    else if (problema == "conveccao") C = montar_conveccao(std::atoi(argv[2]), 20.0);
    else                              C = csr_read_mtx(argv[2]);
    if (C == NULL) { PetscCall(PetscFinalize()); return 1; }

    // Matriz e vetores do PETSc (sem copiar o CSR)
    Mat A;
    Vec x, b;
    PetscCall(MatCreateSeqAIJWithArrays(PETSC_COMM_SELF, C->m, C->n,
                                        C->rowptr, C->colind, C->val, &A));
    PetscCall(MatCreateVecs(A, &x, &b));
    if (problema == "matriz") {
        Vec um;                              // b = A * (1, ..., 1)
        PetscCall(VecDuplicate(x, &um));
        PetscCall(VecSet(um, 1.0));
        PetscCall(MatMult(A, um, b));
        PetscCall(VecDestroy(&um));
    } else {
        PetscCall(VecSet(b, 1.0));           // b = (1, ..., 1)
    }

    KSP ksp;
    PetscCall(KSPCreate(PETSC_COMM_SELF, &ksp));
    PetscCall(KSPSetOperators(ksp, A, A));
    PetscCall(KSPSetFromOptions(ksp));       // método e opções vêm da linha de comando

    std::vector<double> tempos;
    for (int repeticao = 0; repeticao < 5; repeticao++) {
        PetscCall(VecSet(x, 0.0));
        Relogio inicio = agora();
        PetscCall(KSPSolve(ksp, b, x));
        tempos.push_back(segundos_desde(inicio));
    }

    PetscInt its;
    KSPConvergedReason motivo;
    KSPType tipo_ksp;
    PC pc;
    PCType tipo_pc;
    PetscCall(KSPGetIterationNumber(ksp, &its));
    PetscCall(KSPGetConvergedReason(ksp, &motivo));
    PetscCall(KSPGetType(ksp, &tipo_ksp));
    PetscCall(KSPGetPC(ksp, &pc));
    PetscCall(PCGetType(pc, &tipo_pc));

    // Resíduo verdadeiro: ||b - A x|| / ||b||
    Vec r;
    PetscReal norma_r, norma_b;
    PetscCall(VecDuplicate(b, &r));
    PetscCall(MatMult(A, x, r));
    PetscCall(VecAYPX(r, -1.0, b));          // r = b - r
    PetscCall(VecNorm(r, NORM_2, &norma_r));
    PetscCall(VecNorm(b, NORM_2, &norma_b));

    PetscCall(PetscPrintf(PETSC_COMM_SELF, "%s,%s,%s,%s,%d,%d,%.6e,%.6e\n",
                          problema.c_str(), arg.c_str(), tipo_ksp, tipo_pc, (int)its,
                          (int)motivo, (double)(norma_r / norma_b), mediana(tempos)));

    PetscCall(VecDestroy(&r));
    PetscCall(VecDestroy(&x));
    PetscCall(VecDestroy(&b));
    PetscCall(KSPDestroy(&ksp));
    PetscCall(MatDestroy(&A));
    csr_free(C);
    PetscCall(PetscFinalize());
    return 0;
}
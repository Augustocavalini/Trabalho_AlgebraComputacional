// Programa de teste: só confere se o PETSc compila, liga e roda.
#include <petscsys.h>

int main(int argc, char **argv)
{
    // Liga o PETSc (e o MPI). Tem que ser a primeira chamada.
    PetscCall(PetscInitialize(&argc, &argv, NULL, NULL));

    // É o "printf" do PETSc.
    PetscCall(PetscPrintf(PETSC_COMM_WORLD, "PETSc funcionando!\n"));

    // Desliga o PETSc. Tem que ser a última chamada.
    PetscCall(PetscFinalize());
    return 0;
}
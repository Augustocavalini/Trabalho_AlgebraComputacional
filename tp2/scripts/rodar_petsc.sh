#!/bin/bash
# Roda o PETSc em todos os casos e grava results/parte5.csv.
# Uso (pelo make): bash scripts/rodar_petsc.sh matrices/a.mtx matrices/b.mtx
set -e

PROG=./build/parte5_petsc
SAIDA=results/parte5.csv
echo "problema,arg,metodo,precond,iteracoes,motivo,residuo,tempo_s" > "$SAIDA"

COMUM="-ksp_rtol 1e-8 -ksp_atol 0 -ksp_max_it 20000 -ksp_divtol 1e30"
CG="-ksp_type cg -ksp_norm_type unpreconditioned"
GMRES="-ksp_type gmres -ksp_gmres_restart 30 -ksp_gmres_modifiedgramschmidt -ksp_pc_side right -ksp_norm_type unpreconditioned"
BCGS="-ksp_type bcgs -ksp_pc_side right -ksp_norm_type unpreconditioned"

# roda PROBLEMA ARGUMENTO "OPÇÕES DO MÉTODO"
roda () {
    for PC in none jacobi; do
        $PROG "$1" "$2" $COMUM $3 -pc_type $PC | tee -a "$SAIDA"
    done
}

for N in 32 64 128 256; do
    roda poisson   $N "$CG"
    roda poisson   $N "$GMRES"
    roda poisson   $N "$BCGS"
    roda conveccao $N "$GMRES"
    roda conveccao $N "$BCGS"
done

for M in "$@"; do
    case "$M" in                      # o CG só nas matrizes SPD: ponha aqui o nome da sua
        *Pres_Poisson*) roda matriz "$M" "$CG" ;;
    esac
    roda matriz "$M" "$GMRES"
    roda matriz "$M" "$BCGS"
done
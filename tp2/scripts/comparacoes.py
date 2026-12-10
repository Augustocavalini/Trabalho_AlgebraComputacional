"""Fração do tempo em MatMult no PETSc e comparação com o SLEPc.
Uso (dentro de tp2/): make comparacoes
Grava results/parte5_matmult.csv e results/parte8_slepc.csv.
"""
import re
import statistics
import subprocess
import sys

SPD = sys.argv[1]
LIMITE_CASO_S = 900      # um caso mais lento que isto é interrompido
LIMITE_REPETIR_S = 60    # casos mais lentos que isto rodam uma vez só


def rodar(comando):
    return subprocess.run(comando, capture_output=True, text=True, timeout=LIMITE_CASO_S).stdout


def evento(saida, nome):
    """(contagem, tempo) de uma linha da tabela do -log_view."""
    m = re.search(rf"^{nome}\s+(\d+)\s+\S+\s+(\S+)", saida, re.M)
    return (int(m.group(1)), float(m.group(2))) if m else (0, 0.0)


def matmult_petsc():
    opcoes = {"gc": "-ksp_type cg -ksp_norm_type unpreconditioned",
              "gmres": "-ksp_type gmres -ksp_gmres_restart 30 -ksp_gmres_modifiedgramschmidt "
                       "-ksp_pc_side right -ksp_norm_type unpreconditioned",
              "bicgstab": "-ksp_type bcgs -ksp_pc_side right -ksp_norm_type unpreconditioned"}
    casos = [("poisson", "128", m) for m in opcoes] + [("matriz", SPD, m) for m in opcoes]
    with open("results/parte5_matmult.csv", "w") as csv:
        csv.write("problema,metodo,produtos,tempo_matmult_s,tempo_kspsolve_s\n")
        for problema, arg, metodo in casos:
            saida = rodar(["./build/parte5_petsc", problema, arg, *opcoes[metodo].split(),
                           "-ksp_rtol", "1e-8", "-ksp_atol", "0", "-ksp_max_it", "20000",
                           "-ksp_divtol", "1e30", "-pc_type", "none", "-log_view"])
            n, tm = evento(saida, "MatMult")
            _, ts = evento(saida, "KSPSolve")
            nome = "poisson_N128" if problema == "poisson" else "spd"
            csv.write(f"{nome},{metodo},{n},{tm},{ts}\n")
            csv.flush()
            print(f"MatMult {nome} {metodo}: {tm} de {ts} s", flush=True)


CONFIGS = [
    ("ks_maiores", "-eps_type krylovschur -eps_largest_real"),
    ("ks_menores", "-eps_type krylovschur -eps_smallest_real"),
    ("lanczos_maiores", "-eps_type lanczos -eps_lanczos_reorthog full -eps_largest_real"),
    ("lanczos_menores", "-eps_type lanczos -eps_lanczos_reorthog full -eps_smallest_real"),
    ("sinvert_lu", "-st_type sinvert -eps_target 0"),
    ("sinvert_gc", "-st_type sinvert -eps_target 0 -st_ksp_type cg -st_pc_type jacobi "
                   "-st_ksp_rtol 1e-10"),
    ("potencia", "-eps_type power -eps_nev 1 -eps_max_it 100000"),
]


def slepc():
    with open("results/parte8_slepc.csv", "w") as csv:
        csv.write("matriz,config,iteracoes,convergidos,produtos,tempo_s,repeticoes,"
                  "primeiro,erro_max,distintos,situacao\n")
        for nome, problema, arg in [("poisson_N128", "poisson", "128"), ("spd", "matriz", SPD)]:
            for config, opcoes in CONFIGS:
                base = ["./build/parte8_slepc", problema, arg, "-eps_nev", "5",
                        "-eps_tol", "1e-8", *opcoes.split()]
                try:
                    tempos = []
                    while len(tempos) < 5:
                        saida = rodar(base)
                        cab = re.search(r"iterações=(\d+) convergidos=(\d+) tempo=(\S+) s", saida)
                        tempos.append(float(cab.group(3)))
                        if tempos[-1] > LIMITE_REPETIR_S:
                            break
                    pares = [(float(v), float(e)) for v, e in
                             re.findall(r"^\s+(\S+)\s+erro (\S+)", saida, re.M)]
                    pares = pares[:1 if config == "potencia" else 5]
                    log = rodar(base + ["-log_view", "-st_ksp_converged_reason"])
                    produtos, _ = evento(log, "MatMult")
                    if config == "sinvert_gc":
                        # o -log_view não conta os MatMult do GC interno (evento aninhado):
                        # cada iteração dele faz um produto
                        produtos += sum(int(n) for n in re.findall(r"due to \S+ iterations (\d+)", log))
                    primeiro = f"{pares[0][0]:.12e}" if pares else ""
                    erro = f"{max(e for _, e in pares):.2e}" if pares else ""
                    distintos = len({f"{v:.8e}" for v, _ in pares})
                    csv.write(f"{nome},{config},{cab.group(1)},{cab.group(2)},{produtos},"
                              f"{statistics.median(tempos):.6e},{len(tempos)},{primeiro},{erro},"
                              f"{distintos},ok\n")
                    print(f"SLEPc {nome} {config}: {cab.group(2)} pares, "
                          f"{statistics.median(tempos):.2f} s", flush=True)
                except subprocess.TimeoutExpired:
                    csv.write(f"{nome},{config},,,,,,,,,tempo_esgotado\n")
                    print(f"SLEPc {nome} {config}: interrompido", flush=True)
                except AttributeError:
                    csv.write(f"{nome},{config},,,,,,,,,erro\n")
                    print(f"SLEPc {nome} {config}: falhou", flush=True)
                csv.flush()


matmult_petsc()
slepc()

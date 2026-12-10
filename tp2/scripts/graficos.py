"""Gráficos do TP2.
Uso: make graficos
"""
import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def ler_csv(caminho):
    """Devolve uma lista de dicionários, um por linha do CSV."""
    with open(caminho, newline="") as arquivo:
        return list(csv.DictReader(arquivo))


def historico(problema):
    """Resíduo por iteração, com N = 128. Já está pronto."""
    figura, eixos = plt.subplots(figsize=(7, 4.5))
    for caminho in sorted(Path("results/historico").glob(f"{problema}_N128_*.csv")):
        linhas = ler_csv(caminho)
        k = [int(linha["k"]) for linha in linhas]
        residuo = [float(linha["residuo"]) for linha in linhas]
        rotulo = caminho.stem.replace(f"{problema}_N128_", "").replace("_", ", ")
        eixos.semilogy(k, residuo, label=rotulo)
    eixos.set_xlabel("iteração")
    eixos.set_ylabel("||r|| / ||b||")
    eixos.set_title(f"{problema}, N = 128")
    eixos.legend()
    figura.tight_layout()
    figura.savefig(f"figures/historico_{problema}.png", dpi=200)
    plt.close(figura)
    print(f"figures/historico_{problema}.png")


def historico_matriz(nome):
    """Resíduo por iteração de uma matriz do repositório (Parte 4)."""
    figura, eixos = plt.subplots(figsize=(7, 4.5))
    for caminho in sorted(Path("results/historico").glob(f"{nome}_*.csv")):
        linhas = ler_csv(caminho)
        k = [int(linha["k"]) for linha in linhas]
        residuo = [float(linha["residuo"]) for linha in linhas]
        rotulo = caminho.stem.replace(f"{nome}_", "").replace("_", ", ")
        eixos.loglog(k, residuo, label=rotulo, linewidth=0.8)
    eixos.set_xlabel("iteração")
    eixos.set_ylabel("||r|| / ||b||")
    eixos.set_title(nome)
    eixos.legend(fontsize=8)
    figura.tight_layout()
    figura.savefig(f"figures/historico_{nome}.png", dpi=200)
    plt.close(figura)
    print(f"figures/historico_{nome}.png")


def iteracoes_por_N():
    """Iterações em função de N, em log-log, e a taxa de crescimento ajustada."""
    linhas = ler_csv("results/parte3.csv")
    for problema in ["poisson", "conveccao"]:
        # séries[(método, precond)] = lista de pares (N, iterações)
        series = {}
        for linha in linhas:
            if linha["problema"] != problema or linha["convergiu"] == "0":
                continue  # só entram os casos que convergiram
            chave = (linha["metodo"], linha["precond"])
            series.setdefault(chave, []).append((int(linha["N"]), int(linha["iteracoes"])))

        figura, eixos = plt.subplots(figsize=(7, 4.5))
        print(f"\n| {problema}: método | pré-condicionador | taxa em N |")
        print("|---|---|---:|")
        for (metodo, precond), pontos in series.items():
            pontos.sort()
            Ns = [p[0] for p in pontos]
            its = [p[1] for p in pontos]
            taxa = np.polyfit(np.log(Ns), np.log(its), 1)[0] if len(Ns) > 1 else float("nan")
            print(f"| {metodo} | {precond} | {taxa:.2f} |")
            # tracejado no Jacobi, para não esconder a curva sem pré-condicionador
            estilo = "--" if precond == "jacobi" else "-"
            eixos.loglog(Ns, its, estilo, marker="o", label=f"{metodo}, {precond} (taxa {taxa:.2f})")
        eixos.set_xticks([32, 64, 128, 256], ["32", "64", "128", "256"])
        eixos.set_xticks([], minor=True)
        eixos.set_xlabel("N")
        eixos.set_ylabel("iterações")
        eixos.set_title(f"{problema}: iterações em função de N")
        eixos.legend(fontsize=8)
        figura.tight_layout()
        figura.savefig(f"figures/iteracoes_{problema}.png", dpi=200)
        plt.close(figura)
        print(f"figures/iteracoes_{problema}.png")


historico("poisson")
historico("conveccao")
iteracoes_por_N()
historico_matriz("Pres_Poisson")
historico_matriz("wang3")

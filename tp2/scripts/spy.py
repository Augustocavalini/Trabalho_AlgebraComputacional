"""Padrão de esparsidade das matrizes do repositório.
Uso: make spy
"""
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")  # grava em arquivo, sem abrir janela
import matplotlib.pyplot as plt
from scipy.io import mmread

for caminho in sys.argv[1:]:
    nome = Path(caminho).stem
    A = mmread(caminho)
    figura, eixos = plt.subplots(figsize=(5, 5))
    eixos.spy(A, markersize=0.3)
    eixos.set_title(f"{nome}: m = {A.shape[0]}, nnz = {A.nnz}")
    figura.tight_layout()
    figura.savefig(f"figures/spy_{nome}.png", dpi=200)
    plt.close(figura)
    print(f"figures/spy_{nome}.png")
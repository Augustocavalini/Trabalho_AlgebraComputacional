# TP2 — Métodos de Krylov pré-condicionados e cálculo de autovalores

Álgebra Linear Computacional (UFJF), 2026.3 — Augusto De Filippo Cavalini.

## Dependências (Ubuntu)

```bash
sudo apt install build-essential pkg-config petsc-dev slepc-dev liblapacke-dev libopenblas-dev
sudo apt install texlive-latex-extra texlive-lang-portuguese latexmk   # só para o relatório
```

Os gráficos usam um ambiente conda chamado `tp-alc`:

```bash
conda create -n tp-alc python numpy scipy matplotlib
```

Versões usadas: g++ 15.2.0, PETSc 3.24.4, SLEPc 3.24.2, LAPACKE 3.12.1, OpenBLAS 0.3.32.

## Matrizes

As matrizes não estão no repositório. Baixe em formato Matrix Market e coloque os arquivos `.mtx` em `matrices/`:

- `matrices/Pres_Poisson.mtx`: <https://sparse.tamu.edu/ACUSIM/Pres_Poisson>
- `matrices/wang3.mtx`: <https://sparse.tamu.edu/Wang/wang3>

## Como reproduzir

Todos os comandos são rodados dentro de `tp2/`. O `make` compila o que for preciso. `make clean` apaga os binários.

Para refazer tudo (leva vários minutos; não use o computador para outras tarefas durante as medições):

```bash
make parte1 spy testar parte3 reinicio parte4 parte5 parte7 parte8 comparacoes
make graficos relatorio
```

| Item do relatório | Comando | Saída |
|---|---|---|
| Linhas de validação com N = 4 | `make parte1` | terminal |
| Tabela das matrizes | `make parte1` | `results/parte1.csv` |
| Padrão de esparsidade | `make spy` | `figures/spy_*.png` |
| Validação com N = 8 | `make testar` | terminal |
| Tabelas de Poisson e convecção-difusão, taxas | `make parte3` | `results/parte3.csv`, `results/historico/` |
| Estudo do reinício | `make reinicio` | `results/reinicio.csv` |
| Tabela das matrizes do repositório | `make parte4` | `results/parte4.csv`, `results/historico/` |
| Comparação com o PETSc | `make parte5` | `results/parte5.csv` |
| Fração do tempo em MatMult | `make comparacoes` | `results/parte5_matmult.csv` |
| Autovalores E1, E2 e E3 | `make parte7` | `results/e1.csv`, `e2.csv`, `e3.csv` |
| `dsyevd` e Lanczos, N = 32 | `make parte8` | `results/parte8_denso.csv` |
| Problemas maiores | `make parte8` | `results/parte8.csv` |
| SLEPc | `make comparacoes` | `results/parte8_slepc.csv` |
| Gráficos de histórico e de iterações | `make graficos` (depois de `parte3` e `parte4`) | `figures/` |
| Tabelas em LaTeX e o PDF | `make relatorio` | `relatorio/relatorio.pdf` |

## Organização

- `src/`: matrizes (`modelos`), operações vetoriais, Jacobi (`precond`), GC, GMRES e BiCGSTAB (`krylov`), potência,
  inversa e Lanczos (`autovalores`) e um programa por parte. `csr.c` e `csr.h` são o módulo fornecido.
- `scripts/`: execução do PETSc e do SLEPc, gráficos e geração das tabelas.
- `results/`, `figures/`, `relatorio/`: saídas.

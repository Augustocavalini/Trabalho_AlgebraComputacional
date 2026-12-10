"""Gera as tabelas LaTeX do relatório a partir dos CSVs de results/.
Uso (dentro de tp2/): make relatorio
"""
import csv
import math
from pathlib import Path

SAIDA = Path("relatorio/tabelas")
METODOS = {"gc": "GC", "gmres": "GMRES", "bicgstab": "BiCGSTAB"}
PRECOND = {"nenhum": "--", "jacobi": "J"}


def ler(nome):
    with open(f"results/{nome}.csv", newline="") as arquivo:
        return list(csv.DictReader(arquivo))


def num(x, casas=2):
    return f"{float(x):.{casas}f}".replace(".", "{,}")


def inteiro(x):
    return f"{int(x):,}".replace(",", r"\,")


def sci(x, casas=1):
    x = float(x)
    if x == 0:
        return "$0$"
    mantissa, expoente = f"{x:.{casas}e}".split("e")
    return f"${mantissa.replace('.', '{,}')}\\!\\cdot\\!10^{{{int(expoente)}}}$"


def nome_tex(texto):
    return texto.replace("_", r"\_").replace("conveccao", "convecção")


def tabela(arquivo, colunas, cabecalho, linhas, legenda, longa=False):
    corpo = "\n".join("\\midrule" if l is None else " & ".join(l) + r" \\" for l in linhas)
    topo = " & ".join(cabecalho) + r" \\"
    if longa:
        tex = (f"{{\\footnotesize\n\\begin{{longtable}}{{{colunas}}}\n"
               f"\\caption{{{legenda}}}\\label{{tab:{arquivo}}}\\\\\n\\toprule\n{topo}\n\\midrule\n\\endfirsthead\n"
               f"\\toprule\n{topo}\n\\midrule\n\\endhead\n\\bottomrule\n\\endlastfoot\n{corpo}\n\\end{{longtable}}}}\n")
    else:
        tex = (f"\\begin{{table}}[H]\\centering\\footnotesize\n\\caption{{{legenda}}}\\label{{tab:{arquivo}}}\n"
               f"\\begin{{tabular}}{{{colunas}}}\n\\toprule\n{topo}\n\\midrule\n{corpo}\n"
               f"\\bottomrule\n\\end{{tabular}}\n\\end{{table}}\n")
    (SAIDA / f"{arquivo}.tex").write_text(tex, encoding="utf-8")


def parte1():
    linhas = []
    for l in ler("parte1"):
        nome = Path(l["matriz"]).stem
        linhas.append([nome_tex(nome), inteiro(l["m"]), inteiro(l["nnz"]), num(l["nnz_por_linha"]),
                       "sim" if l["simetrica"] == "1" else "não", "sim" if l["diag_nula"] == "1" else "não"])
    tabela("parte1", "lrrrcc", ["matriz", "$m$", "nnz", "nnz/$m$", "simétrica", "diag. nula"], linhas,
           "Características das matrizes (convecção com $\\gamma=20$).")


def linha_execucao(l, primeira, erro=False):
    fracao = 100 * float(l["tempo_matvec_s"]) / float(l["tempo_s"])
    linha = [primeira, METODOS[l["metodo"]], PRECOND[l["precond"]], inteiro(l["iteracoes"]),
             inteiro(l["produtos"]), sci(l["tempo_s"], 2), num(1000 * float(l["tempo_por_it_s"]), 3),
             num(fracao, 0), l["vetores"], sci(l["residuo"])]
    if erro:
        linha.append(sci(l["erro_inf"]))
    return linha


CABECALHO = ["método", "$M$", "it.", "prod.", "tempo (s)", "ms/it.", r"\% Ax", "vet.", "res. verd."]


def partes3e4():
    dados = ler("parte3")
    for problema, titulo in [("poisson", "Poisson"), ("conveccao", "convecção-difusão")]:
        linhas, anterior = [], None
        for l in (x for x in dados if x["problema"] == problema):
            if anterior and l["N"] != anterior:
                linhas.append(None)
            anterior = l["N"]
            linhas.append(linha_execucao(l, l["N"]))
        tabela(f"parte3_{problema}", "rlcrrrrrrr", ["$N$"] + CABECALHO, linhas,
               f"Problema de {titulo}. $M$: -- sem pré-condicionador, J Jacobi.")
    linhas = []
    for l in ler("parte4"):
        linha = linha_execucao(l, nome_tex(l["problema"]), erro=True)
        if l["convergiu"] == "0":
            linha[3] += r"$^{*}$"
        linhas.append(linha)
    tabela("parte4", "llcrrrrrrrr", ["matriz"] + CABECALHO + [r"$\|\hat x-x\|_\infty$"], linhas,
           "Matrizes do repositório. $^{*}$ não convergiu em 20\\,000 iterações.")


def taxas():
    series = {}
    for l in ler("parte3"):
        if l["convergiu"] == "1":
            chave = (l["problema"], l["metodo"], l["precond"])
            series.setdefault(chave, []).append((math.log(int(l["N"])), math.log(int(l["iteracoes"]))))
    linhas = []
    for (problema, metodo, precond), p in series.items():
        mx = sum(x for x, _ in p) / len(p)
        my = sum(y for _, y in p) / len(p)
        a = sum((x - mx) * (y - my) for x, y in p) / sum((x - mx) ** 2 for x, _ in p)
        linhas.append([nome_tex(problema), METODOS[metodo], PRECOND[precond], num(a)])
    tabela("taxas", "llcr", ["problema", "método", "$M$", "expoente $p$ (it. $\\propto N^p$)"], linhas,
           "Taxa de crescimento das iterações, ajustada em escala log-log.")


def reinicio():
    linhas, anterior = [], None
    for l in ler("reinicio"):
        chave = (l["N"], l["problema"])
        if anterior and chave != anterior:
            linhas.append(None)
        anterior = chave
        linhas.append([nome_tex(l["problema"]), l["N"], l["reinicio"], inteiro(l["iteracoes"]),
                       inteiro(l["produtos"]), sci(l["tempo_s"], 2), l["vetores"], sci(l["residuo"])])
    tabela("reinicio", "lrrrrrrr", ["problema", "$N$", r"$\ell$", "it.", "prod.", "tempo (s)", "vet.", "res. verd."],
           linhas, "Estudo do reinício: GMRES($\\ell$) com Jacobi.")


def parte5():
    meus = {}
    for l in ler("parte3"):
        meus[(l["problema"], l["N"], l["metodo"], l["precond"])] = l
    for l in ler("parte4"):
        meus[("matriz", l["problema"], l["metodo"], l["precond"])] = l
    nomes_ksp = {"cg": "gc", "gmres": "gmres", "bcgs": "bicgstab"}
    linhas = []
    for p in ler("parte5"):
        precond = "jacobi" if p["precond"] == "jacobi" else "nenhum"
        metodo = nomes_ksp[p["metodo"]]
        if p["problema"] == "matriz":
            chave = ("matriz", Path(p["arg"]).stem, metodo, precond)
            caso = nome_tex(chave[1])
        else:
            chave = (p["problema"], p["arg"], metodo, precond)
            caso = f"{nome_tex(p['problema'])[:5]}. {p['arg']}"
        m = meus[chave]
        it_p = int(p["iteracoes"])
        linhas.append([caso, METODOS[metodo], PRECOND[precond], inteiro(m["iteracoes"]), inteiro(it_p),
                       sci(m["residuo"]), sci(p["residuo"]), sci(m["tempo_s"]), sci(p["tempo_s"]),
                       num(1000 * float(m["tempo_por_it_s"]), 3), num(1000 * float(p["tempo_s"]) / it_p, 3)])
    tabela("parte5", "llcrrrrrrrr",
           ["caso", "método", "$M$", "it.", "it. P", "res.", "res. P", "t (s)", "t P (s)", "ms/it.", "ms/it. P"],
           linhas, "Implementação própria e PETSc (colunas com P).", longa=True)


def exatos_poisson(N):
    h = 1.0 / (N + 1)
    s = [math.sin(j * math.pi * h / 2) ** 2 for j in range(1, N + 1)]
    return sorted(4 / h ** 2 * (a + b) for a in s for b in s)


def e1():
    dados = ler("e1")
    nomes = {"potencia": "potência", "inversa": "inversa", "lanczos_maiores": "Lanczos (5 maiores)",
             "lanczos_menores": "Lanczos (5 menores)"}
    linhas = []
    for N in ("32", "64"):
        ex = exatos_poisson(int(N))
        maior = ex[-1]
        segundo = next(v for v in reversed(ex) if maior - v > 1e-8 * maior)
        estimativa = {"potencia": segundo / maior, "inversa": ex[0] / ex[1]}
        for metodo, rotulo in nomes.items():
            g = [l for l in dados if l["N"] == N and l["metodo"] == metodo]
            l = g[0]
            r = estimativa.get(metodo)
            linhas.append([N, rotulo, inteiro(l["iteracoes"]),
                           inteiro(math.log(1e-8) / math.log(r)) if r else "--",
                           inteiro(l["iteracoes_internas"]), inteiro(l["produtos"]), sci(l["tempo_s"], 2),
                           sci(max(float(x["erro_rel"]) for x in g)), sci(max(float(x["residuo"]) for x in g))])
        if N == "32":
            linhas.append(None)
    tabela("e1", "rlrrrrrrr",
           ["$N$", "método", "it.", "it. est.", "it. GC", "prod.", "tempo (s)", "maior erro", "maior res."],
           linhas, "E1: validação com o espectro conhecido do Poisson.")

    ex = exatos_poisson(32)
    linhas = []
    for metodo, rotulo in [("lanczos_menores", "menores"), ("lanczos_maiores", "maiores")]:
        for l in (x for x in dados if x["N"] == "32" and x["metodo"] == metodo):
            theta = float(l["theta"])
            mult = sum(abs(v - theta) <= 1e-6 * theta for v in ex)
            linhas.append([rotulo, l["indice"], num(theta, 4), str(mult), l["copias"]])
        if metodo == "lanczos_menores":
            linhas.append(None)
    tabela("e1_copias", "lcrcc", ["extremo", "$i$", r"$\theta_i$", "multiplicidade exata", "cópias achadas"],
           linhas, "E1, $N=32$: autovalores achados pelo Lanczos e sua multiplicidade.")


def e2():
    linhas = [[sci(l["tau"], 0), l["externas"], inteiro(l["gc_total"]), inteiro(l["produtos"]),
               sci(l["tempo_s"], 2), sci(l["residuo"]), sci(l["erro_rel"]),
               "sim" if l["convergiu"] == "1" else "não"] for l in ler("e2")]
    tabela("e2", "crrrrrrc", [r"$\tau$", "externas", "it. GC", "prod.", "tempo (s)", "resíduo", "erro rel.", "conv."],
           linhas, "E2: potência inversa no Poisson, $N=64$, $\\sigma=0$.")


def e3():
    nomes = {"poisson_N32": "Poisson 32", "poisson_N64": "Poisson 64", "spd": r"Pres\_Poisson"}
    versoes = {"A": "$A$", "escalada": "esc."}
    a, b = [], []
    for l in ler("e3"):
        chave = [nomes[l["matriz"]], versoes[l["versao"]]]
        a.append(chave + [sci(l["lmax"], 3)] + [sci(l[f"l{i}"], 3) for i in range(1, 6)])
        b.append(chave + [sci(l["kappa"], 3), num(l["raiz_kappa"], 1), l["passos_max"],
                          inteiro(l["passos_min"]), sci(l["residuo_lmin"]),
                          "sim" if l["convergiu"] == "1" else "não"])
    tabela("e3_espectro", "llrrrrrr",
           ["matriz", "", r"$\lambda_{\max}$"] + [rf"$\lambda_{i}$" for i in range(1, 6)], a,
           "E3: maior e cinco menores autovalores (esc.: $D^{-1/2}AD^{-1/2}$).")
    tabela("e3_kappa", "llrrrrrc",
           ["matriz", "", r"$\kappa_2$", r"$\sqrt{\kappa_2}$", "passos máx.", "passos mín.",
            r"res. $\lambda_{\min}$", "conv."], b,
           "E3: condicionamento e passos do Lanczos.")


def matriz_nome(chave):
    return {"poisson_N128": "Poisson 128", "spd": r"Pres\_Poisson"}[chave]


def matmult():
    linhas = []
    for l in ler("parte5_matmult"):
        tm, ts = float(l["tempo_matmult_s"]), float(l["tempo_kspsolve_s"])
        # fração do código próprio no mesmo caso, sem pré-condicionador
        if l["problema"] == "spd":
            meu = next(x for x in ler("parte4") if x["problema"] == "Pres_Poisson"
                       and x["metodo"] == l["metodo"] and x["precond"] == "nenhum")
        else:
            meu = next(x for x in ler("parte3") if x["problema"] == "poisson" and x["N"] == "128"
                       and x["metodo"] == l["metodo"] and x["precond"] == "nenhum")
        linhas.append([matriz_nome(l["problema"]), METODOS[l["metodo"]], inteiro(l["produtos"]),
                       num(100 * tm / ts, 0),
                       num(100 * float(meu["tempo_matvec_s"]) / float(meu["tempo_s"]), 0)])
    tabela("matmult", "llrrr", ["matriz", "método", "MatMult (5 resoluções)", r"\% PETSc", r"\% próprio"],
           linhas, "Fração do tempo no produto matriz-vetor, sem pré-condicionador.")


def parte8_denso():
    nomes = {"dsyevd": r"\texttt{dsyevd}", "lanczos_maiores": "Lanczos (maiores)",
             "lanczos_menores": "Lanczos (menores)"}
    linhas = [[nomes[l["metodo"]], inteiro(l["autovalores"]),
               "--" if l["passos"] == "0" else l["passos"], sci(l["tempo_s"], 2), sci(l["erro_rel_max"])]
              for l in ler("parte8_denso")]
    tabela("parte8_denso", "lrrrr", ["método", "autovalores", "passos", "tempo (s)", "maior erro rel."],
           linhas, "Poisson $N=32$ ($m=1024$): espectro denso e Lanczos.")


def parte8():
    grupos = {}
    for l in ler("parte8"):
        grupos.setdefault((l["matriz"], l["extremo"]), []).append(l)
    resumo, valores = [], []
    for (matriz, extremo), g in grupos.items():
        l = g[0]
        rotulo = "menor (inversa)" if extremo == "menor_inversa" else extremo
        resumo.append([matriz_nome(matriz), rotulo, inteiro(l["passos"]), inteiro(l["produtos"]),
                       sci(l["tempo_s"], 2), l["repeticoes"],
                       sci(max(float(x["residuo"]) for x in g)), "sim" if l["convergiu"] == "1" else "não"])
        if extremo != "menor_inversa":
            valores.append([matriz_nome(matriz), extremo] + [sci(x["valor"], 6) for x in g])
    tabela("parte8", "llrrrrrc",
           ["matriz", "extremo", "it.", "prod.", "tempo (s)", "execuções", "maior res.", "conv."], resumo,
           "Problemas maiores. Na inversa, it. são as externas e prod. inclui o GC interno.")
    tabela("parte8_valores", "llrrrrr", ["matriz", "extremo"] + [f"$\\theta_{i}$" for i in range(1, 6)],
           valores, "Autovalores extremos achados pelo Lanczos.")


def slepc():
    nomes = {"ks_maiores": "Krylov--Schur, maiores", "ks_menores": "Krylov--Schur, menores",
             "lanczos_maiores": "Lanczos, maiores", "lanczos_menores": "Lanczos, menores",
             "sinvert_lu": "inversa desl., LU", "sinvert_gc": "inversa desl., GC",
             "potencia": "potência (1 par)"}
    linhas, anterior = [], None
    for l in ler("parte8_slepc"):
        if anterior and l["matriz"] != anterior:
            linhas.append(None)
        anterior = l["matriz"]
        inicio = [matriz_nome(l["matriz"]), nomes[l["config"]]]
        if l["situacao"] != "ok":
            linhas.append(inicio + [r"\multicolumn{7}{c}{" + l["situacao"].replace("_", " ") + "}"])
            continue
        linhas.append(inicio + [inteiro(l["iteracoes"]), l["convergidos"], inteiro(l["produtos"]),
                                sci(l["tempo_s"], 2), l["repeticoes"],
                                sci(l["erro_max"]) if l["erro_max"] else "--",
                                l["distintos"] if l["config"] != "potencia" and l["convergidos"] != "0" else "--"])
    tabela("slepc", "llrrrrrrr",
           ["matriz", "configuração", "it.", "conv.", "MatMult", "tempo (s)", "exec.", "maior erro", "dist."],
           linhas, "SLEPc, nev=5 e tol $10^{-8}$. O erro é o relativo de \\texttt{EPSComputeError}; dist.: valores distintos entre os 5 primeiros.")


SAIDA.mkdir(parents=True, exist_ok=True)
for funcao in (parte1, partes3e4, taxas, reinicio, parte5, e1, e2, e3,
               matmult, parte8_denso, parte8, slepc):
    funcao()
print(f"tabelas gravadas em {SAIDA}/")

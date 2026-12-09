# TP2 — Passo a passo

Métodos de Krylov pré-condicionados e cálculo de autovalores. Este guia diz **o que fazer e em que ordem**; quem
escreve o código, roda os comandos e faz os commits é você. Cada etapa termina com um **ponto de verificação**
(como saber que deu certo) e uma **sugestão de commit**.

Convenções do guia:

`$` indica um comando para rodar no terminal, a partir da raiz do repositório, salvo quando indicado.

Os nomes de arquivos e funções são sugestões, no mesmo estilo do TP1. Pode trocá-los, desde que mantenha a
organização.

* [ ] Quando o guia mostra um algoritmo, ele vem em pseudocódigo: a tradução para C++ é sua.

---

## Etapa 0 — Visão geral

| Etapa                                   | O que você entrega no fim dela                                   |
| --------------------------------------- | ----------------------------------------------------------------- |
| 1. Organização do repositório        | pasta `tp2/` com o módulo CSR do professor                     |
| 2. Instalação                         | PETSc, SLEPc e LAPACKE funcionando, com um programa de teste      |
| 3. Matrizes do repositório             | duas ou mais matrizes em `tp2/matrices/`                        |
| 4. Parte 1                              | montagem dos problemas modelo em CSR e tabela de caracterização |
| 5. Parte 2                              | GC, GMRES(ℓ) e BiCGSTAB, com e sem Jacobi, validados             |
| 6. Parte 3                              | experimentos com os problemas modelo e gráficos                  |
| 7. Parte 4                              | experimentos com as matrizes do repositório                      |
| 8. Parte 5                              | comparação com o PETSc                                          |
| 9. Parte 6                              | potência, potência inversa e Lanczos                            |
| 10. Parte 7                             | experimentos E1, E2 e E3                                          |
| 11. Parte 8                             | problemas maiores, `dsyevd` e, se quiser, SLEPc                 |
| 12. Relatório, README e apresentação | PDF com até 15 páginas                                          |

As Partes 2 e 6 são as que mais exigem programação. As demais são, em grande parte, laços que chamam essas funções
e gravam CSVs.

---

## Etapa 1 — Organização do repositório

O TP1 está na raiz do repositório. Para não misturar os dois, crie o TP2 em uma pasta própria.

1. Crie a estrutura:

   ```bash
   $ mkdir -p tp2/src tp2/scripts tp2/matrices tp2/results tp2/figures tp2/relatorio
   $ cp ~/Downloads/Trabalho2_ALC/csr/csr.c ~/Downloads/Trabalho2_ALC/csr/csr.h tp2/src/
   $ touch tp2/matrices/.gitkeep
   ```
2. Acrescente ao `.gitignore` da raiz as linhas abaixo, para não versionar as matrizes nem o que é compilado:

   ```gitignore
   tp2/build/
   tp2/matrices/*
   !tp2/matrices/.gitkeep
   ```
3. Crie `tp2/README.md` com um título e uma frase. Você vai completá-lo ao longo do trabalho.

**Ponto de verificação:** `git status` mostra `tp2/` com `csr.c`, `csr.h`, `README.md` e `matrices/.gitkeep`.

**Commit:** `git add .gitignore tp2 && git commit -m "TP2: estrutura inicial e módulo CSR do professor"`

---

## Etapa 2 — Instalação das bibliotecas

### 2.1 Pacotes

O LAPACK e o LAPACKE já estão instalados desde o TP1. Faltam o PETSc e o SLEPc:

```bash
$ sudo apt update
$ sudo apt install petsc-dev slepc-dev
```

No Ubuntu 26.04, isso instala a versão 3.24, acima da 3.19 que o enunciado exige. O `libopenmpi-dev` vem junto,
como dependência.

### 2.2 Descobrir os caminhos

O enunciado usa `PETSC_DIR=/usr/lib/petscdir/petsc3.19/...`, mas na sua versão o nome da pasta muda. Descubra o
caminho certo:

```bash
$ ls /usr/lib/petscdir/ /usr/lib/slepcdir/
$ pkg-config --list-all | grep -i -E "petsc|slepc"
```

- Se o `pkg-config` listar o PETSc, use `pkg-config --cflags --libs <nome>` no Makefile. É o jeito mais simples.
- Se não listar, use as pastas que o `ls` mostrou, como no exemplo do enunciado, trocando `3.19` pela sua versão.

Anote, para o relatório, a versão exata:

```bash
$ pkg-config --modversion <nome-do-petsc>        # ou: dpkg -l petsc-dev slepc-dev
```

### 2.3 Programa de teste

Escreva `tp2/src/teste_petsc.cpp` com três chamadas: `PetscInitialize`, um `PetscPrintf` com a mensagem que você
quiser e `PetscFinalize`. Compile com `mpicxx` (o compilador C++ do MPI) e os caminhos da 2.2, e rode:

```bash
$ ./teste_petsc -help | head        # lista as opções do PETSc: sinal de que está tudo ligado
```

Todas as execuções do TP2 são seriais: rode os programas diretamente, sem `mpirun`.

### 2.4 Variáveis de ambiente

Assim como no TP1, as medições usam uma única thread:

```bash
$ export OPENBLAS_NUM_THREADS=1
$ export OMP_NUM_THREADS=1
```

Coloque isso também nos alvos do Makefile que medem tempo.

**Ponto de verificação:** o programa de teste compila, roda e imprime a mensagem.

**Commit:** `git commit -m "TP2: teste de instalação do PETSc"`

---

## Etapa 3 — Matrizes do repositório

O enunciado pede **pelo menos duas** matrizes da SuiteSparse, com 10⁴ ≤ m ≤ 10⁶: **pelo menos uma SPD e pelo menos
uma não simétrica**.

1. Escolha as matrizes. A tabela do enunciado é só uma referência. Uma combinação razoável para começar, por ser
   menor e mais rápida de testar, é `ACUSIM/Pres_Poisson` (SPD) e `Wang/wang3` ou `Averous/epb1` (não simétricas).
2. Baixe pela página de cada uma, como `https://sparse.tamu.edu/ACUSIM/Pres_Poisson`, no formato **Matrix Market**,
   e descompacte o `.mtx` em `tp2/matrices/`.
3. No TP1, os downloads da SuiteSparse davam erro 403. Se isso continuar, tente de novo mais tarde ou em outra rede.
   Se não der, fale com o professor antes de trocar de fonte: estas matrizes não estão no repositório do NIST.
4. Anote, para o relatório, a origem do problema, m, nnz e se é SPD, que aparecem na página de cada matriz.
5. Coloque no `tp2/README.md` os nomes e os links. O enunciado proíbe incluir as matrizes no repositório.

**Ponto de verificação:** as matrizes estão em `tp2/matrices/` e o `git status` não as mostra.

**Commit:** `git commit -m "TP2: README com as matrizes escolhidas"`

---

## Etapa 4 — Parte 1: montagem e caracterização

### 4.1 Arquivos sugeridos

| Arquivo                                  | Conteúdo                                                                              |
| ---------------------------------------- | -------------------------------------------------------------------------------------- |
| `src/modelos.hpp`, `src/modelos.cpp` | `CSR* montar_poisson(int N)` e `CSR* montar_conveccao(int N, double gamma)`        |
| `src/parte1.cpp`                       | lê as matrizes, monta os modelos e imprime a tabela                                   |
| `Makefile`                             | compila o `csr.c` com `gcc`, o resto com `g++` e, só na Parte 5, com `mpicxx` |

O `csr.h` já tem `extern "C"`, então você pode incluí-lo direto no C++.

### 4.2 Montagem direta em CSR

Use a ordem natural: a incógnita do ponto (i, j) da malha é `k = j*N + i`, com `i, j = 0, ..., N-1`,
`h = 1/(N+1)` e `β = γh/2`.

Cada linha `k` tem até 5 coeficientes. Para as colunas ficarem em **ordem crescente**, como o `csr_check` exige,
escreva os vizinhos nesta ordem, pulando os que estiverem fora da malha:

| Vizinho          | Condição para existir | Coluna     | Valor               |
| ---------------- | ----------------------- | ---------- | ------------------- |
| sul, (i, j−1)   | `j > 0`               | `k − N` | `−(1 + β)/h²`  |
| oeste, (i−1, j) | `i > 0`               | `k − 1` | `−(1 + β)/h²`  |
| centro, (i, j)   | sempre                  | `k`      | `4/h²`           |
| leste, (i+1, j)  | `i < N−1`            | `k + 1`  | `−(1 − β)/h²` |
| norte, (i, j+1)  | `j < N−1`            | `k + N`  | `−(1 − β)/h²` |

No Poisson, γ = 0, então β = 0 e os quatro vizinhos valem `−1/h²`.

Roteiro da função:

1. Calcule `m = N*N` e `nnz = 5*N*N − 4*N`. Chame `csr_alloc(m, m, nnz)`.
2. Percorra `k = 0, ..., m−1`. Para cada linha, escreva os vizinhos que existem em `colind` e `val` e avance um
   contador `p`.
3. Ao terminar a linha `k`, grave `rowptr[k+1] = p`.
4. No fim, confira `p == nnz` e chame `csr_check`.

### 4.3 Validação com N = 4

Com N = 4: `m = 16`, `nnz = 64`, `h = 0,2` e `4/h² = 100`. Imprima a linha `k = 5`, ou seja, `i = 1`, `j = 1`.

| Problema                               | Colunas       | Valores esperados           |
| -------------------------------------- | ------------- | --------------------------- |
| Poisson                                | 1, 4, 5, 6, 9 | −25, −25, 100, −25, −25 |
| Convecção-difusão (γ = 20, β = 2) | 1, 4, 5, 6, 9 | −75, −75, 100, 25, 25     |

Confira também uma linha de canto, como `k = 0`, que tem só 3 coeficientes. Coloque essas linhas no relatório como
validação.

### 4.4 Tabela de caracterização

Para cada matriz (os dois modelos com N = 32, 64, 128, 256 e as do repositório), calcule:

- `m`, `nnz` e `nnz/m`;
- **se é simétrica**: para cada coeficiente `a_ij`, procure `a_ji` na linha `j` e compare. As colunas de cada linha
  estão ordenadas, então dá para usar busca binária;
- **se a diagonal tem zeros**: procure a coluna `i` na linha `i`. A falta dela também conta como zero.
  Isso importa para o Jacobi, que divide pela diagonal.

Grave tudo em `results/parte1.csv`.

### 4.5 Padrão de esparsidade

O enunciado pede a figura só das matrizes do repositório. Adapte o `scripts/spy.py` do TP1: o `scipy.io.mmread`
lê o `.mtx` e o `matplotlib` desenha o padrão. Use o ambiente `tp-alc` que já existe.

**Ponto de verificação:** o `csr_check` devolve 0 em todas as matrizes; a linha 5 confere com a tabela da 4.3; o
Poisson é simétrico e o modelo de convecção não é.

**Commit:** `git commit -m "TP2 Parte 1: montagem em CSR e caracterização"`

---

## Etapa 5 — Parte 2: métodos de Krylov

É a etapa mais longa. Faça um método por vez, validando antes de passar ao próximo.

### 5.1 Operações com vetores

Em `src/vetores.hpp/.cpp`, escreva funções simples, todas com laços explícitos:

- `produto_interno(x, y)`;
- `norma2(x)`;
- `axpy(alfa, x, y)`, que faz `y = y + alfa*x`;
- `copiar(x, y)` e `escalar(alfa, x)`.

O enunciado exige que você implemente essas operações, sem usar BLAS.

### 5.2 Pré-condicionador

Em `src/precond.hpp/.cpp`:

- um tipo que diz se o pré-condicionador é `nenhum` (M = I) ou `jacobi`;
- `criar_jacobi(A)`, que guarda `1/a_ii` de cada linha e avisa se algum `a_ii` for zero;
- `aplicar(z, r)`, que faz `z_i = r_i/a_ii` no Jacobi ou copia `r` em `z` sem pré-condicionador.

### 5.3 Interface comum

Os três métodos devem ter a mesma interface, como pede o enunciado:

- **entrada:** a matriz `A` (CSR), `b`, `x0`, a tolerância `ε`, `kmax` e o pré-condicionador. O GMRES recebe
  também `ℓ`;
- **saída:** uma estrutura com `x`, o número de iterações, o histórico de `‖r_k‖₂/‖b‖₂`, o número de produtos
  matriz-vetor e se convergiu ou por que parou.

Conte os produtos matriz-vetor em um único lugar, por exemplo com uma função `multiplicar(A, x, y, contador)` que
chama `csr_matvec` e soma 1 no contador. Isso evita esquecer algum.

Critério de parada, igual para todos: `‖r_k‖₂/‖b‖₂ < 10⁻⁸`, com o resíduo que o próprio método já tem, ou
`k = kmax = 20000`. No fim, calcule sempre o **resíduo verdadeiro** `‖b − A x_k‖₂/‖b‖₂`. Esse produto extra é
só para o relatório: não o conte nas iterações.

### 5.4 Gradientes conjugados pré-condicionados

```text
r = b − A x0;  z = M⁻¹ r;  p = z;  ρ = rᵀz
para k = 1, 2, ..., kmax
    q = A p
    α = ρ / (pᵀq)
    x = x + α p
    r = r − α q
    se ‖r‖/‖b‖ < ε: parar
    z = M⁻¹ r
    ρ_novo = rᵀz
    β = ρ_novo / ρ;  ρ = ρ_novo
    p = z + β p
```

Aqui `r` é o resíduo **não pré-condicionado**, o que corresponde à opção `-ksp_norm_type unpreconditioned` do
PETSc.

### 5.5 GMRES(ℓ) com pré-condicionamento à direita

Recomendo pré-condicionar **à direita**: resolve-se `A M⁻¹ u = b` e depois `x = M⁻¹ u`. A vantagem é que o resíduo
que o método acompanha é o resíduo verdadeiro, sem pré-condicionador, e assim o critério de parada fica igual ao dos
outros métodos. Justifique essa escolha no relatório, como o enunciado pede.

```text
para cada ciclo (reinício):
    r = b − A x;  β = ‖r‖                               ← 1 produto por ciclo
    se β/‖b‖ < ε: parar
    v_1 = r/β;  g = (β, 0, ..., 0)
    para j = 1, ..., ℓ:                                  ← cada j é uma iteração
        z = M⁻¹ v_j
        w = A z                                          ← 1 produto
        para i = 1, ..., j:            (Gram-Schmidt modificado)
            h_ij = wᵀ v_i
            w = w − h_ij v_i
        h_{j+1,j} = ‖w‖
        se h_{j+1,j} ≠ 0: v_{j+1} = w / h_{j+1,j}
        aplique as rotações antigas 1, ..., j−1 à coluna j de H
        calcule a rotação j, que zera h_{j+1,j}, e aplique-a à coluna j e a g
        se |g_{j+1}|/‖b‖ < ε, ou h_{j+1,j} = 0: sair do laço
    resolva o sistema triangular superior H(1:j, 1:j) y = g(1:j)
    x = x + M⁻¹ (V_j y)
```

Rotações de Givens:

- **para calcular a rotação j:** com `a = h_jj` e `b = h_{j+1,j}`, faça `r = hypot(a, b)`, `c = a/r`, `s = b/r`,
  `h_jj = r` e `h_{j+1,j} = 0`. No vetor `g`, faça `g_{j+1} = −s·g_j` e depois `g_j = c·g_j`;
- **para aplicar uma rotação antiga i à coluna j:** com `t = c_i·h_ij + s_i·h_{i+1,j}`, faça
  `h_{i+1,j} = −s_i·h_ij + c_i·h_{i+1,j}` e depois `h_ij = t`.

O valor `|g_{j+1}|` é a norma do resíduo atual, sem nenhum produto a mais. O PETSc conta cada `j` como uma iteração,
então conte da mesma forma. Guarde a base `V` com ℓ + 1 vetores de tamanho m.

### 5.6 BiCGSTAB com pré-condicionamento à direita

É o algoritmo do enunciado, com `M⁻¹` aplicado antes de cada produto por `A`:

```text
r = b − A x0;  r̂ = r;  ρ_ant = α = ω = 1;  v = p = 0
para k = 0, 1, ..., kmax−1
    ρ = r̂ᵀ r                         (se ρ = 0: falha)
    β = (ρ/ρ_ant)(α/ω);  ρ_ant = ρ
    p = r + β (p − ω v)
    p̂ = M⁻¹ p
    v = A p̂
    α = ρ / (r̂ᵀ v)
    s = r − α v
    se ‖s‖/‖b‖ < ε: x = x + α p̂; parar
    ŝ = M⁻¹ s
    t = A ŝ
    ω = (tᵀ s)/(tᵀ t)                 (se ω = 0: falha)
    x = x + α p̂ + ω ŝ
    r = s − ω t
    se ‖r‖/‖b‖ < ε: parar
```

Cada passagem completa pelo laço é uma iteração, com dois produtos por A.

### 5.7 Validação

Para cada método, rode o Poisson e a convecção-difusão com N = 8, com e sem Jacobi:

- o resíduo verdadeiro final deve ficar abaixo de 10⁻⁸ ou muito perto disso;
- o GC só se aplica ao Poisson;
- sem pré-condicionador, o GC no Poisson com N = 8 (m = 64) deve convergir em bem menos que 64 iterações;
- a comparação do número de iterações com o PETSc, que o enunciado pede aqui, fica pronta na Etapa 8. Você pode
  fazer a Etapa 8 parcialmente agora, só com N = 8, se quiser validar mais cedo.

Anote quantos vetores de tamanho m cada método guarda, contando no seu código. O GC usa poucos vetores, o GMRES(ℓ)
usa cerca de ℓ + algumas unidades e o BiCGSTAB fica no meio. Esse número vai para a tabela da Parte 3.

**Ponto de verificação:** os três métodos convergem com N = 8, e o resíduo verdadeiro concorda com o resíduo que o
método calculou.

**Commits:** um por método, por exemplo `"TP2 Parte 2: GC pré-condicionado"`, `"... GMRES(l)"` e `"... BiCGSTAB"`.

---

## Etapa 6 — Parte 3: problemas modelo

Crie `src/parte3.cpp`. Para cada problema, cada N ∈ {32, 64, 128, 256}, cada método aplicável e cada
pré-condicionador (nenhum e Jacobi), com ℓ = 30 no GMRES, faça o seguinte:

1. Rode **5 vezes** e guarde a **mediana** do tempo total. O tempo por iteração é o total dividido pelo número de
   iterações.
2. Grave em `results/parte3.csv`: problema, N, método, pré-condicionador, iterações, produtos matriz-vetor, tempo
   total, tempo por iteração, vetores guardados e resíduo verdadeiro final.
3. Para N = 128, grave o histórico do resíduo de cada caso, por exemplo em `results/historico_<problema>_<método>_<pc>.csv`.
4. **Estudo do reinício:** para N = 64 e 128, nos dois problemas, rode o GMRES(ℓ) com Jacobi para
   ℓ ∈ {10, 30, 100}. Grave iterações, tempo e memória, que é ℓ + 1 vetores da base mais os vetores auxiliares.

Gráficos, em `scripts/` com Python:

- **histórico do resíduo**, com N = 128: um gráfico por problema, todos os métodos, eixo y em escala logarítmica;
- **iterações em função de N**, em escala log-log. Ajuste uma reta a `log(iterações) × log(N)` para estimar a taxa
  de crescimento de cada método, como na Tabela de inclinações do TP1.

O N = 256 tem m = 65.536. Sem pré-condicionador eficiente, alguns métodos podem precisar de milhares de iterações.
Rode esse caso por último e em segundo plano.

**Ponto de verificação:** o CSV tem todas as combinações, e os gráficos abrem sem erro.

**Commit:** `git commit -m "TP2 Parte 3: experimentos com os problemas modelo"`

---

## Etapa 7 — Parte 4: matrizes do repositório

1. Reaproveite o programa da Parte 3 com as matrizes do repositório, por exemplo passando os `.mtx` na linha de
   comando, como no TP1.
2. Use `x = (1, ..., 1)`, calcule `b = A x` e comece com `x0 = 0`. O GC só roda nas SPD.
3. Além das colunas da Parte 3, grave o **erro** `‖x̂ − x‖∞` e o histórico do resíduo de **cada** caso.
4. Se algum método não convergir em 20.000 iterações, isso também é um resultado: registre até onde o resíduo chegou
   e investigue o motivo no histórico. Ele estagnou, oscilou ou divergiu?

**Commit:** `git commit -m "TP2 Parte 4: matrizes do repositório"`

---

## Etapa 8 — Parte 5: comparação com o PETSc

### 8.1 Programa

Crie `src/parte5_petsc.cpp`, compilado com `mpicxx` e os caminhos da Etapa 2.2. Roteiro:

1. `PetscInitialize(&argc, &argv, NULL, NULL)`.
2. Monte ou leia a matriz com as suas funções, que devolvem `CSR*`.
3. Crie a matriz do PETSc **com os mesmos vetores**:
   `MatCreateSeqAIJWithArrays(PETSC_COMM_SELF, m, m, A->rowptr, A->colind, A->val, &M)`.
4. Crie `b` e `x`:
   - nos problemas modelo, `b = 1`, com `VecSet(b, 1.0)`, como no enunciado;
   - nas matrizes do repositório, `b = A·1`: crie um vetor com 1, faça `MatMult(M, um, b)` e conte esse produto
     à parte.
5. `KSPCreate`, `KSPSetOperators`, `KSPSetFromOptions` e `KSPSolve`, medindo o tempo do `KSPSolve` com
   `std::chrono`.
6. Leia `KSPGetIterationNumber` e `KSPGetConvergedReason`. Calcule o resíduo verdadeiro com o seu `csr_matvec`,
   pegando o vetor com `VecGetArrayRead`.
7. Libere tudo e chame `PetscFinalize`.

### 8.2 Opções

O método e o pré-condicionador vêm da linha de comando. Use as opções da tabela do enunciado e, para o GMRES e o
BiCGSTAB, as que correspondem à **sua** escolha. Com pré-condicionamento à direita, isso é:

```text
-ksp_pc_side right -ksp_norm_type unpreconditioned
```

Rode uma vez com `-ksp_view` para conferir o lado do pré-condicionador e a norma que o PETSc realmente usou.
Nem toda combinação é aceita por todos os métodos. Se o PETSc recusar ou trocar alguma, **documente** a diferença no
relatório, como o enunciado pede.

Para não digitar as opções à mão, escreva um script, por exemplo `scripts/rodar_petsc.sh`, que percorre problemas,
N, métodos e pré-condicionadores e grava `results/parte5.csv`.

### 8.3 O que comparar

Para cada caso das Partes 3 e 4, compare iterações, resíduo verdadeiro final e tempos total e por iteração. Para a
questão 6:

- **no seu código:** acumule o tempo gasto dentro do `csr_matvec`;
- **no PETSc:** rode com `-log_view` e leia as linhas `MatMult` e `KSPSolve`.

**Ponto de verificação:** com N = 8, as iterações do seu código e as do PETSc batem ou ficam muito próximas.
Se não baterem, quase sempre a causa é norma ou lado do pré-condicionador diferentes.

**Commit:** `git commit -m "TP2 Parte 5: comparação com o PETSc"`

### 8.4 Questões para discussão das Partes 1 a 5

Responda cada uma com os seus dados:

| Questão                                                  | Dados que respondem                                               |
| --------------------------------------------------------- | ----------------------------------------------------------------- |
| 1. Por que o Jacobi não muda as iterações nos modelos? | a diagonal é constante, 4/h², em toda a matriz                  |
| 2. GC × GMRES(30) × BiCGSTAB no Poisson                 | iterações, produtos e tempo da Parte 3; efeito do reinício     |
| 3. Crescimento das iterações com N                      | gráfico log-log da Parte 3 e o crescimento de κ₂ visto em aula |
| 4. Efeito de ℓ                                           | estudo do reinício; casos sem convergência                      |
| 5. BiCGSTAB × GMRES                                      | históricos; resíduo calculado × resíduo verdadeiro            |
| 6. Diferenças em relação ao PETSc                      | Parte 5 e a fração do tempo em `MatMult`                      |

---

## Etapa 9 — Parte 6: autovalores

Crie `src/autovalores.hpp/.cpp`. Em todos os métodos, o autopar `(θ, x)`, com `‖x‖₂ = 1`, é aceito quando
`‖A x − θ x‖₂/|θ| < 10⁻⁸`.

### 9.1 Método da potência

```text
x = x0/‖x0‖
para k = 1, 2, ...
    y = A x
    θ = xᵀ y                      (quociente de Rayleigh, pois ‖x‖ = 1)
    se ‖y − θ x‖/|θ| < tol: parar
    x = y/‖y‖
```

O teste reaproveita o `y = A x` que você já calculou, sem produto extra.

### 9.2 Potência inversa com deslocamento σ

Cada iteração resolve `(A − σI) y = x_{k−1}` com o **seu** GC, quando `A − σI` é SPD, ou com o seu GMRES(ℓ), sem
fatoração. A tolerância interna τ é um parâmetro.

- Para não montar `A − σI`, faça o resolvedor receber o deslocamento: o produto vira `A v − σ v`. Isso exige que o
  seu GC e o seu GMRES aceitem um σ opcional, que vale 0 por padrão.
- O total de produtos matriz-vetor inclui os do resolvedor interno, como o E1 pede.

### 9.3 Lanczos com reortogonalização completa

Siga o algoritmo do enunciado e guarde a base `V` inteira. A cada passo `j`:

1. Monte `α_1..j` e `β_1..j−1`.
2. Chame `LAPACKE_dstev(LAPACK_COL_MAJOR, 'V', j, d, e, Z, j)`, em que `d` é uma cópia de `α`, `e` é uma cópia de
   `β` e `Z` recebe os autovetores `s_i`. Use cópias, porque a `dstev` sobrescreve `d` e `e`.
3. Para cada valor de Ritz que você quer, calcule a estimativa de parada `β_j·|último elemento de s_i|/|θ_i|`.
   Ela não custa nenhum produto.
4. Pare quando os 5 maiores (ou os 5 menores) passarem do teste. Calcule os vetores de Ritz `y_i = V_j s_i` e
   **confira** a estimativa com o resíduo verdadeiro `‖A y_i − θ_i y_i‖`.

A `dstev` é a única rotina da LAPACK permitida aqui, junto com a `dsyevd` da Parte 8. Ela está no LAPACKE, que você
já usou no TP1.

### 9.4 Opcional: escolha um

- **(a) Iteração do quociente de Rayleigh**, com o GMRES como resolvedor interno. É a mais direta, porque reaproveita
  o que você já tem. Não use o GC, porque `A − θI` é indefinida.
- **(b) Iteração de subespaço** com p vetores.
- **(c) QR com deslocamento de Wilkinson** para a tridiagonal `T_k`, comparado com a `dstev`.

**Ponto de verificação:** no Poisson com N = 8, compare os resultados com a fórmula exata da Etapa 10.1.

**Commit:** `git commit -m "TP2 Parte 6: potência, inversa e Lanczos"`

---

## Etapa 10 — Parte 7: experimentos com autovalores

### 10.1 E1 — espectro conhecido

1. Escreva uma função que gera todos os autovalores exatos do Poisson,
   `λ_jk = (4/h²)(sin²(jπh/2) + sin²(kπh/2))`, para j, k = 1, ..., N, e os ordena. Ela serve para medir erros e
   contar multiplicidades: como λ_jk = λ_kj, os autovalores com j ≠ k aparecem duas vezes.
2. Para N = 32 e 64, calcule:

   - λmax pela potência;
   - λmin pela potência inversa, com σ = 0 e GC interno com τ = 10⁻¹⁰;
   - os 5 maiores e os 5 menores pelo Lanczos.

   Use o **mesmo x0 aleatório** em todos os métodos, com semente fixa.
3. Reporte iterações, produtos (incluindo os internos), tempo e `|θ − λ|/λ`.
4. Compare as iterações com `k ≈ ln(tol)/ln r`, em que `r` é a razão entre os dois autovalores relevantes:
   λ₂/λ₁ na potência e λ_min/λ_2,min na inversa. Diga quantas cópias de cada autovalor duplo cada método encontra.

### 10.2 E2 — tolerância do resolvedor interno

No Poisson com N = 64 e σ = 0, rode a inversa com τ ∈ {10⁻¹, 10⁻², 10⁻⁴, 10⁻⁶, 10⁻⁸, 10⁻¹⁰} e no máximo 100
iterações externas. Reporte as iterações externas, o total de iterações do GC, o resíduo final do autopar e o erro
do autovalor.

### 10.3 E3 — condicionamento e pré-condicionamento

1. Escreva uma função que monta `D^{−1/2} A D^{−1/2}` em CSR: cada coeficiente vira `a_ij/√(a_ii·a_jj)`, com a
   mesma estrutura.
2. Para o Poisson com N = 32 e 64 e para a sua matriz SPD do repositório, calcule λmax, os 5 menores e
   κ₂ = λmax/λmin, para `A` e para a versão escalada.
3. Compare `√κ₂` com as iterações do GC, com e sem Jacobi, das Partes 3 e 4. No Poisson, a matriz escalada é
   `A·h²/4`, então o espectro só muda de escala, e κ₂ fica igual.

**Commit:** `git commit -m "TP2 Parte 7: experimentos E1, E2 e E3"`

---

## Etapa 11 — Parte 8: problemas maiores e LAPACK

1. **Poisson com N = 32 (m = 1024):**
   - monte a forma densa a partir do CSR;
   - calcule o espectro completo com `LAPACKE_dsyevd(LAPACK_COL_MAJOR, 'N', 'L', m, A, m, w)`;
   - compare o tempo com o do Lanczos para 5 autovalores e o erro com a fórmula exata.
2. **Poisson com N = 128 e a matriz SPD do repositório:** calcule os 5 maiores e os 5 menores com os seus métodos.
   Reporte iterações, produtos, tempo e resíduo.
   - Os 5 maiores saem rápido pelo Lanczos.
   - Os 5 menores podem exigir muitos passos de Lanczos, porque ficam próximos entre si em relação à largura do
     espectro. Se o custo ficar alto, documente o que aconteceu e use a potência inversa para conferir λmin.
3. **Opcional, SLEPc:** escreva `src/parte8_slepc.cpp` com o código do enunciado e rode as configurações da tabela
   dele. Os produtos matriz-vetor saem da linha `MatMult` do `-log_view`.

### 11.1 Questões para discussão das Partes 6 a 8

| Questão                                           | Dados que respondem                                                |
| -------------------------------------------------- | ------------------------------------------------------------------ |
| 1. Potência × inversa                            | iterações do E1 e as razões r de cada método, para N = 32 e 64 |
| 2. Potência × Lanczos no mesmo espaço de Krylov | E1; relação entre Lanczos e GC vista em aula                     |
| 3. Melhor τ no E2                                 | custo total de GC por τ; erro do autovalor × resíduo            |
| 4. As estimativas do E3 explicam as iterações?   | √κ₂ × iterações; distribuição dos autovalores              |
| 5. Autovalores duplos                              | quantas cópias o Lanczos e o SLEPc encontram                      |

**Commit:** `git commit -m "TP2 Parte 8: problemas maiores e comparação com a LAPACK"`

---

## Etapa 12 — Relatório, README e apresentação

### 12.1 Relatório: PDF com até 15 páginas

Siga a ordem dos entregáveis do enunciado:

1. Descrição e justificativa das matrizes.
2. Implementações: estruturas de dados e decisões, como o lado do pré-condicionador e a forma de contar
   iterações e produtos.
3. Máquina: processador, memória, compilador e flags, versões do PETSc, da LAPACK e do SLEPc, se usado.
4. Resultados das Partes 1 a 8, em tabelas e gráficos.
5. Respostas às questões para discussão.
6. Conclusões.

O `scripts/gerar_relatorio.py` do TP1 pode servir de base, porque já lê CSVs e monta tabelas. Lembre-se de
instalar o `reportlab` no ambiente `tp-alc` se for usá-lo.

### 12.2 README

Para cada tabela e figura do relatório, o README deve dizer qual comando a gera e em que arquivo ela fica, como no
TP1. Inclua também como compilar, as versões das bibliotecas e os links das matrizes.

### 12.3 Apresentação

O enunciado se contradiz: o início fala em 20 minutos, e a seção de entregáveis, em 15. Confirme com o professor.
Foque nos resultados e na discussão, não no código.

**Commit final:** `git commit -m "TP2: relatório e README"` e depois `git push`.

---

## Checklist final

- [ ] `make` compila tudo do zero em uma máquina limpa, seguindo o README.
- [ ] O `csr_check` passa em todas as matrizes montadas.
- [ ] Os três métodos rodam com e sem Jacobi e reportam iterações, produtos, histórico e resíduo verdadeiro.
- [ ] Cada tempo é a mediana de pelo menos 5 execuções, em um único processo.
- [ ] A comparação com o PETSc documenta o lado do pré-condicionador e a norma usada.
- [ ] Os autovalores do Poisson batem com a fórmula exata.
- [ ] Cada tabela e figura do relatório tem o seu comando no README.
- [ ] As matrizes não estão no repositório, só os nomes e os links.
- [ ] O relatório tem no máximo 15 páginas.

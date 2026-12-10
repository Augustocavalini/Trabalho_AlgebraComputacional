# Makefile do TP2. As linhas recuadas começam com TAB, não com espaços.

# ---------- compiladores e opções ----------
CC       = gcc
CXX      = g++
CXX_MPI  = mpicxx
CFLAGS   = -O2 -march=native -Wall
CXXFLAGS = -O2 -march=native -std=c++17 -Wall
LDLIBS   = -llapacke -lopenblas

# O pkg-config informa onde o PETSc e o SLEPc estão instalados
PETSC_CFLAGS = $(shell pkg-config --cflags PETSc)
PETSC_LIBS   = $(shell pkg-config --libs PETSc)
SLEPC_CFLAGS = $(shell pkg-config --cflags SLEPc PETSc)
SLEPC_LIBS   = $(shell pkg-config --libs SLEPc PETSc)

# Variáveis de ambiente para tudo o que o make rodar
export OPENBLAS_NUM_THREADS = 1
export OMP_NUM_THREADS      = 1
export OMPI_MCA_btl         = self
export OMPI_MCA_pml         = ob1

# ---------- grupos de arquivos compilados ----------
BUILD   = build
BASE    = $(BUILD)/csr.o $(BUILD)/modelos.o
KRYLOV  = $(BASE) $(BUILD)/vetores.o $(BUILD)/precond.o $(BUILD)/krylov.o
AUTO    = $(KRYLOV) $(BUILD)/autovalores.o
HEADERS = $(wildcard src/*.h src/*.hpp)

# Matrizes usadas nas Partes 1, 4, 5, 7 e 8
MATRIZES   = $(wildcard matrices/*.mtx)
MATRIZ_SPD = matrices/Pres_Poisson.mtx

.PHONY: teste_petsc parte1 testar parte3 reinicio parte4 parte5 parte7 parte8 slepc comparacoes spy graficos relatorio clean

# ---------- regras de compilação ----------
$(BUILD):
	mkdir -p $(BUILD)

$(BUILD)/csr.o: src/csr.c src/csr.h | $(BUILD)
	$(CC) $(CFLAGS) -c $< -o $@

# Regra geral: qualquer src/NOME.cpp vira build/NOME.o
$(BUILD)/%.o: src/%.cpp $(HEADERS) | $(BUILD)
	$(CXX) $(CXXFLAGS) -Isrc -c $< -o $@

$(BUILD)/teste_petsc: src/teste_petsc.cpp | $(BUILD)
	$(CXX_MPI) $(CXXFLAGS) $(PETSC_CFLAGS) $< -o $@ $(PETSC_LIBS)

$(BUILD)/parte1: $(BUILD)/parte1.o $(BASE)
	$(CXX) $^ -o $@

$(BUILD)/testar_krylov: $(BUILD)/testar_krylov.o $(KRYLOV)
	$(CXX) $^ -o $@

$(BUILD)/experimentos: $(BUILD)/experimentos.o $(KRYLOV)
	$(CXX) $^ -o $@

$(BUILD)/parte5_petsc: src/parte5_petsc.cpp $(BASE) $(HEADERS) | $(BUILD)
	$(CXX_MPI) $(CXXFLAGS) -Isrc $(PETSC_CFLAGS) src/parte5_petsc.cpp $(BASE) -o $@ $(PETSC_LIBS)

$(BUILD)/parte7: $(BUILD)/parte7.o $(AUTO)
	$(CXX) $^ -o $@ $(LDLIBS)

$(BUILD)/parte8: $(BUILD)/parte8.o $(AUTO)
	$(CXX) $^ -o $@ $(LDLIBS)

$(BUILD)/parte8_slepc: src/parte8_slepc.cpp $(BASE) $(HEADERS) | $(BUILD)
	$(CXX_MPI) $(CXXFLAGS) -Isrc $(SLEPC_CFLAGS) src/parte8_slepc.cpp $(BASE) -o $@ $(SLEPC_LIBS)

# ---------- comandos ----------
teste_petsc: $(BUILD)/teste_petsc
	./$(BUILD)/teste_petsc

parte1: $(BUILD)/parte1
	mkdir -p results
	./$(BUILD)/parte1 $(MATRIZES)

testar: $(BUILD)/testar_krylov
	./$(BUILD)/testar_krylov

parte3: $(BUILD)/experimentos
	mkdir -p results/historico
	./$(BUILD)/experimentos modelos

reinicio: $(BUILD)/experimentos
	mkdir -p results
	./$(BUILD)/experimentos reinicio

parte4: $(BUILD)/experimentos
	mkdir -p results/historico
	./$(BUILD)/experimentos matrizes $(MATRIZES)

parte5: $(BUILD)/parte5_petsc
	mkdir -p results
	bash scripts/rodar_petsc.sh $(MATRIZES)

parte7: $(BUILD)/parte7
	mkdir -p results
	./$(BUILD)/parte7 $(MATRIZ_SPD)

parte8: $(BUILD)/parte8
	mkdir -p results
	./$(BUILD)/parte8 $(MATRIZ_SPD)

slepc: $(BUILD)/parte8_slepc

# MatMult no PETSc (questão 6) e configurações do SLEPc (Parte 8)
comparacoes: $(BUILD)/parte5_petsc $(BUILD)/parte8_slepc
	mkdir -p results
	python3 scripts/comparacoes.py $(MATRIZ_SPD)

spy:
	mkdir -p figures
	conda run -n tp-alc python scripts/spy.py $(MATRIZES)

graficos:
	mkdir -p figures
	conda run -n tp-alc python scripts/graficos.py

relatorio:
	python3 scripts/gerar_tabelas.py
	cd relatorio && latexmk -pdf -interaction=nonstopmode -halt-on-error relatorio.tex

clean:
	rm -rf $(BUILD)
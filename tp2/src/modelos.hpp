// Montagem das matrizes dos problemas modelo.
#pragma once
#include "csr.h"
#include <vector>

CSR *montar_poisson(int N);                    // Problema 1
CSR *montar_conveccao(int N, double gamma);    // Problema 2
CSR *montar_escalada(const CSR *A);            // D^(-1/2) A D^(-1/2), usada na Etapa 10
std::vector<double> autovalores_poisson(int N);
#include "vetores.hpp"

#include <cmath>

#include "medicao.hpp"

double produto_interno(const Vetor &x, const Vetor &y)
{
    double soma = 0.0;
    for (size_t i = 0; i < x.size(); i++) {
        soma += x[i] * y[i];
    }
    return soma;
}

double norma2(const Vetor &x)
{
    return std::sqrt(produto_interno(x, x));
}

void axpy(double alfa, const Vetor &x, Vetor &y)
{
    for (size_t i = 0; i < x.size(); i++) {
        y[i] += alfa * x[i];
    }
}

void escalar(double alfa, Vetor &x)
{
    for (size_t i = 0; i < x.size(); i++) {
        x[i] *= alfa;
    }
}

void multiplicar(const CSR *A, const Vetor &x, Vetor &y, Contador &c, double sigma)
{
    Relogio inicio = agora();
    csr_matvec(A, x.data(), y.data());
    c.segundos += segundos_desde(inicio);
    c.produtos += 1;

    if (sigma != 0.0) {
        axpy(-sigma, x, y);
    }
}
#pragma once
#include <algorithm>
#include <chrono>
#include <vector>

typedef std::chrono::steady_clock::time_point Relogio;

inline Relogio agora() { return std::chrono::steady_clock::now(); }

inline double segundos_desde(Relogio inicio)
{
    return std::chrono::duration<double>(agora() - inicio).count();
}

// Recebe uma cópia dos tempos, ordena e devolve o do meio.
inline double mediana(std::vector<double> v)
{
    std::sort(v.begin(), v.end());
    return v[v.size() / 2];
}
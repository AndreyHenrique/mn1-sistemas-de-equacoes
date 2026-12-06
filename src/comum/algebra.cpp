// =============================================================================
// algebra.cpp — multiplica() de comum.h (matriz x vetor e matriz x matriz).
// Lança std::invalid_argument se as dimensões não casam.
// =============================================================================
#include <cstddef>
#include <stdexcept>

#include "comum/comum.h"

Vetor multiplica(const Matriz& M, const Vetor& v) {
    Vetor r(M.size(), 0.0);
    for (std::size_t i = 0; i < M.size(); ++i) {
        if (M[i].size() != v.size())
            throw std::invalid_argument("multiplica: dimensoes incompativeis (matriz x vetor)");
        for (std::size_t j = 0; j < v.size(); ++j) r[i] += M[i][j] * v[j];
    }
    return r;
}

Matriz multiplica(const Matriz& M, const Matriz& N) {
    const std::size_t linhas = M.size();
    const std::size_t colunas = N.empty() ? 0 : N[0].size();
    Matriz r(linhas, Vetor(colunas, 0.0));
    for (std::size_t i = 0; i < linhas; ++i) {
        if (M[i].size() != N.size())
            throw std::invalid_argument("multiplica: dimensoes incompativeis (matriz x matriz)");
        for (std::size_t k = 0; k < N.size(); ++k) {
            if (N[k].size() != colunas)
                throw std::invalid_argument("multiplica: a segunda matriz nao e retangular");
            for (std::size_t j = 0; j < colunas; ++j) r[i][j] += M[i][k] * N[k][j];
        }
    }
    return r;
}

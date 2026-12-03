// =============================================================================
// stub_multiplica.cpp — Implementação TEMPORÁRIA das funções multiplica()
//
// Serve só para testar o Jacobi antes do módulo do Ismael ficar pronto.
// NÃO entra no build final: na integração, o Vini usa a versão do Ismael.
// =============================================================================
#include "comum/comum.h"

Vetor multiplica(const Matriz& M, const Vetor& v) {
    Vetor r(M.size(), 0.0);
    for (std::size_t i = 0; i < M.size(); ++i)
        for (std::size_t j = 0; j < v.size(); ++j) r[i] += M[i][j] * v[j];
    return r;
}

Matriz multiplica(const Matriz& M, const Matriz& N) {
    const std::size_t linhas = M.size(), colunas = N.empty() ? 0 : N[0].size();
    Matriz r(linhas, Vetor(colunas, 0.0));
    for (std::size_t i = 0; i < linhas; ++i)
        for (std::size_t k = 0; k < N.size(); ++k)
            for (std::size_t j = 0; j < colunas; ++j) r[i][j] += M[i][k] * N[k][j];
    return r;
}

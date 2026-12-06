// =============================================================================
// gauss_seidel.cpp — Método de Gauss-Seidel (Guilherme)
// =============================================================================
#include "metodos/gauss_seidel.h"

namespace seidel {

Vetor passo(const Matriz& A, const Vetor& c, const Vetor& xAnterior) {
    const std::size_t n = A.size();
    Vetor x = xAnterior;  // x[j] com j < i vai sendo sobrescrito por x(k+1); j > i segue x(k)
    for (std::size_t i = 0; i < n; ++i) {
        double soma = 0.0;
        for (std::size_t j = 0; j < n; ++j)
            if (j != i) soma += A[i][j] * x[j];  // j < i: valor novo; j > i: valor antigo
        x[i] = (c[i] - soma) / A[i][i];
    }
    return x;
}

iterativo::SolucaoSistema resolverSistema(const Matriz& A, const Vetor& c, double eps,
                                          int maxIter) {
    return iterativo::resolverSistema(A, c, eps, maxIter, passo);
}

}  // namespace seidel

// Pipeline completo do enunciado: A^-1 coluna por coluna e depois d = A^-1 * b
Resultado gaussSeidel(const Entrada& e) {
    return iterativo::calcularInversaESolucao(e, "Gauss-Seidel", seidel::passo);
}

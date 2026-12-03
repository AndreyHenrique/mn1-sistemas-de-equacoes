// =============================================================================
// gauss_jacobi.cpp — Método de Gauss-Jacobi (Andrey)
// =============================================================================
#include "metodos/gauss_jacobi.h"

namespace jacobi {

Vetor passo(const Matriz& A, const Vetor& c, const Vetor& xAnterior) {
    const std::size_t n = A.size();
    Vetor x(n);
    for (std::size_t i = 0; i < n; ++i) {
        double soma = 0.0;
        for (std::size_t j = 0; j < n; ++j)
            if (j != i) soma += A[i][j] * xAnterior[j];  // só valores de x(k)
        x[i] = (c[i] - soma) / A[i][i];
    }
    return x;
}

iterativo::SolucaoSistema resolverSistema(const Matriz& A, const Vetor& c, double eps,
                                          int maxIter) {
    return iterativo::resolverSistema(A, c, eps, maxIter, passo);
}

}  // namespace jacobi

// Pipeline completo do enunciado: A^-1 coluna por coluna e depois d = A^-1 * b
Resultado gaussJacobi(const Entrada& e) {
    return iterativo::calcularInversaESolucao(e, "Gauss-Jacobi", jacobi::passo);
}

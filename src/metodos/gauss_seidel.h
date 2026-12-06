// =============================================================================
// gauss_seidel.h — Método de Gauss-Seidel (Guilherme)
//
// Fórmula de iteração (para a linha i):
//
//   x_i(k+1) = ( c_i - Σ_{j<i} a_ij * x_j(k+1) - Σ_{j>i} a_ij * x_j(k) ) / a_ii
//
// Cada componente usa os valores JÁ ATUALIZADOS nesta mesma iteração (j < i)
// e os valores da iteração anterior (j > i).
// (É essa a diferença para o Gauss-Jacobi, que só usa x(k).)
//
// A função principal, gaussSeidel(Entrada), está declarada em comum.h.
// =============================================================================
#ifndef GAUSS_SEIDEL_H
#define GAUSS_SEIDEL_H

#include "comum/comum.h"
#include "metodos/metodos_iterativos.h"

namespace seidel {

// Um passo do método: calcula x(k+1) a partir de x(k).
Vetor passo(const Matriz& A, const Vetor& c, const Vetor& xAnterior);

// Resolve UM sistema Ax = c por Gauss-Seidel (com histórico das iterações).
iterativo::SolucaoSistema resolverSistema(const Matriz& A, const Vetor& c, double eps,
                                          int maxIter);

}  // namespace seidel

#endif  // GAUSS_SEIDEL_H

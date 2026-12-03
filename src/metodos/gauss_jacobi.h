// =============================================================================
// gauss_jacobi.h — Método de Gauss-Jacobi (Andrey)
//
// Fórmula de iteração (para a linha i):
//
//   x_i(k+1) = ( c_i - Σ_{j≠i} a_ij * x_j(k) ) / a_ii
//
// Todas as componentes de x(k+1) usam SOMENTE valores da iteração anterior x(k).
// (É essa a diferença para o Gauss-Seidel, que usa os valores já atualizados.)
//
// A função principal, gaussJacobi(Entrada), está declarada em comum.h.
// =============================================================================
#ifndef GAUSS_JACOBI_H
#define GAUSS_JACOBI_H

#include "comum/comum.h"
#include "metodos/metodos_iterativos.h"

namespace jacobi {

// Um passo do método: calcula x(k+1) a partir de x(k).
Vetor passo(const Matriz& A, const Vetor& c, const Vetor& xAnterior);

// Resolve UM sistema Ax = c por Gauss-Jacobi (com histórico das iterações).
iterativo::SolucaoSistema resolverSistema(const Matriz& A, const Vetor& c, double eps,
                                          int maxIter);

}  // namespace jacobi

#endif  // GAUSS_JACOBI_H

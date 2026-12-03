// =============================================================================
// metodos_iterativos.h — Infraestrutura comum aos métodos iterativos
//
// Tudo o que Jacobi e Seidel têm em comum fica aqui:
//   - validação da entrada (dimensões, diagonal não nula, eps, maxIter)
//   - chute inicial e critério de parada (iguais para os dois métodos)
//   - laço de iterações para UM sistema Ax = c
//   - montagem de A^-1 coluna por coluna (A * col_j = e_j) e d = A^-1 * b
//
// Cada método só precisa fornecer o seu "passo": a regra que gera x(k+1) a
// partir de x(k). Assim Jacobi e Seidel ficam comparáveis por construção.
// =============================================================================
#ifndef METODOS_ITERATIVOS_H
#define METODOS_ITERATIVOS_H

#include <functional>
#include <string>
#include <vector>

#include "comum/comum.h"

namespace iterativo {

// Um passo de método iterativo: recebe A, c e x(k); devolve x(k+1).
using Passo = std::function<Vetor(const Matriz& A, const Vetor& c, const Vetor& xAnterior)>;

// Resultado da resolução de UM sistema Ax = c
struct SolucaoSistema {
    Vetor              x;               // última aproximação
    int                iteracoes = 0;   // k ao parar
    bool               convergiu = false;
    std::string        erro;            // motivo, quando não convergiu
    std::vector<Vetor> historico;       // x(0), x(1), ..., x(k) — útil p/ slides e demo
    std::vector<double> distancias;     // distância relativa em cada iteração (k >= 1)
};

// Verifica n, dimensões de A e b, eps > 0, maxIter > 0 e diagonal não nula.
// Devolve true se a entrada é válida; caso contrário preenche 'erro'.
bool validarEntrada(const Entrada& e, std::string& erro);

// x0[i] = c[i] / A[i][i]
Vetor chuteInicial(const Matriz& A, const Vetor& c);

// max|atual - anterior| / max|atual|  (se max|atual| == 0, usa a diferença absoluta)
double distanciaRelativa(const Vetor& atual, const Vetor& anterior);

// Itera x(k+1) = passo(x(k)) até distanciaRelativa < eps ou k == maxIter.
// Interrompe também se algum valor virar infinito/NaN (divergência).
SolucaoSistema resolverSistema(const Matriz& A, const Vetor& c, double eps, int maxIter,
                               const Passo& passo);

// Monta A^-1 resolvendo A * col_j = e_j para j = 1..n com o 'passo' dado
// e calcula d = A^-1 * b. É o pipeline completo pedido no enunciado.
Resultado calcularInversaESolucao(const Entrada& e, const std::string& nomeMetodo,
                                  const Passo& passo);

}  // namespace iterativo

#endif  // METODOS_ITERATIVOS_H

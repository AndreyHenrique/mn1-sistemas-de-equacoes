// =============================================================================
// comum.h — Contrato comum da equipe (Tema 2: A^-1 por Gauss-Jacobi / Seidel)
//
// Responsável: Vini (líder). Este arquivo define os tipos e as assinaturas que
// TODOS os módulos usam. Qualquer mudança aqui deve ser combinada com o grupo.
// =============================================================================
#ifndef COMUM_H
#define COMUM_H

#include <string>
#include <vector>

using Matriz = std::vector<std::vector<double>>;
using Vetor  = std::vector<double>;

// Dados de entrada do problema (preenchidos pelo módulo de E/S — Ismael)
struct Entrada {
    int    n = 0;           // número de deslocamentos
    Matriz A;               // matriz das propriedades [A] (n x n)
    Vetor  b;               // vetor dos termos independentes {b} (n)
    double eps = 1e-4;      // precisão ε
    int    maxIter = 1000;  // limite de iterações por sistema
};

// Resultado de um método (devolvido por gaussJacobi / gaussSeidel)
struct Resultado {
    std::string      metodo;         // "Gauss-Jacobi" ou "Gauss-Seidel"
    Matriz           Ainv;           // A^-1
    Vetor            d;              // d = A^-1 * b
    std::vector<int> iterPorColuna;  // iterações gastas em cada coluna de A^-1
    bool             ok = true;
    std::string      erro;           // descrição do problema quando ok == false
};

// Regras iguais para os dois métodos iterativos (ver metodos_iterativos.h):
//   chute inicial: x0[i] = c[i] / A[i][i]
//   parada: max|x(k) - x(k-1)| / max|x(k)| < eps   OU   k == maxIter

// Álgebra básica — módulo de E/S/utilitários (Ismael)
Vetor  multiplica(const Matriz& M, const Vetor& v);
Matriz multiplica(const Matriz& M, const Matriz& N);

// Métodos
Resultado gaussJacobi(const Entrada& e);  // Andrey
Resultado gaussSeidel(const Entrada& e);  // Guilherme

#endif  // COMUM_H

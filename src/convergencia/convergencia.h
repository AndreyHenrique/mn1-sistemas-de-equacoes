
#ifndef CONVERGENCIA_H
#define CONVERGENCIA_H

#include <iosfwd>
#include <string>

#include "comum/comum.h"

// Critérios de convergência 

// |a_ii| > soma de |a_ij| (j != i) em todas as linhas
struct CriterioLinhas {
    Vetor             diagonal;          // |a_ii| de cada linha
    Vetor             somaFora;          // soma de |a_ij|, j != i, de cada linha
    std::vector<bool> dominante;         // |a_ii| > soma de |a_ij|  (linha i)
    bool              satisfeito;        // todas as linhas dominantes
};

// beta_i = ( sum_{j<i} |a_ij| beta_j + sum_{j>i} |a_ij| ) / |a_ii|.  max(beta_i) < 1, entao Seidel converge.
struct CriterioSassenfeld {
    Vetor  beta;        // beta_i de cada linha 
    double maximo;      // max(beta_i)
    bool   satisfeito;  // maximo < 1
};

// Lançam std::invalid_argument se A estiver vazia ou não for quadrada.
CriterioLinhas criterioLinhas(const Matriz& A);
CriterioSassenfeld criterioSassenfeld(const Matriz& A);

// Imprime a tabela alfa_i / beta_i e a conclusão de cada critério (pronta para os slides).
void imprimirCriterios(std::ostream& os, const Matriz& A);


// Verificação dos resultados (norma do máximo)
double erroMaximoInversa(const Matriz& A, const Matriz& Ainv);          // max |(A*Ainv - I)_ij|
double residuoMaximo(const Matriz& A, const Vetor& d, const Vetor& b);  // max |(A*d - b)_i|

// Calibração com o sistema padrão do enunciado
Matriz matrizPadrao();
Vetor  bPadrao();
Matriz inversaExataPadrao();           
Vetor  deslocamentosExatosPadrao();    

// A Entrada lida (do arquivo dados/calibracao.txt ou digitada) é o sistema padrão?
bool ehSistemaPadrao(const Entrada& e);

struct Calibracao {
    bool        ehSistemaPadrao = false;  // A e b da Entrada são os do enunciado?
    bool        metodoOk = false;         // o método devolveu ok == true e dimensões coerentes?
    double      erroInversaExata = 0;     // max |Ainv - Ainv_exata|          (só no sistema padrão)
    double      erroDExato = 0;           // max |d - d_exato|                (só no sistema padrão)
    double      erroAAinv = 0;            // max |A*Ainv - I|
    double      residuo = 0;              // max |A*d - b|
    double      erroDConsistente = 0;     // max |d - Ainv*b| (d deve ser A^-1 b)
    bool        verificacaoOk = false;    // as três checagens gerais <= tolerância (vale p/ qualquer sistema)
    bool        aprovada = false;         // verificacaoOk e erros contra a solução exata <= tolerância (sistema padrão)
    std::string motivo;                   // explica quando não aprovada ou não aplicável
};

Calibracao checarCalibracao(const Entrada& e, const Resultado& r, double tolerancia);

void imprimirCalibracao(std::ostream& os, const Resultado& r, const Calibracao& c, double tolerancia);

#endif 
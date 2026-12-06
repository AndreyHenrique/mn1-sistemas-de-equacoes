// =============================================================================
// quadro_resposta.h — Quadro resposta Jacobi x Seidel (David)
//
// Roda cada método em vários casos (arquivos de dados/casos/) e monta o
// quadro resposta pedido no item d) do enunciado:
//
//   caso | n | eps | d | iterações por coluna | erro de A·A^-1 | resíduo | max|di| | situação
//
// e uma tabela de comparação Jacobi x Seidel com os critérios de convergência
// (critério das linhas e de Sassenfeld, do módulo convergencia/).
//
// Os métodos entram como parâmetro (gaussJacobi / gaussSeidel, de comum.h):
//
//   std::vector<quadro::Caso> casos;  std::string erro;
//   quadro::lerListaDeCasos("dados/casos/casos.txt", casos, erro);
//   quadro::Quadro q = quadro::montar(casos, {gaussJacobi, gaussSeidel});
//   quadro::imprimir(std::cout, q);
// =============================================================================
#ifndef QUADRO_RESPOSTA_H
#define QUADRO_RESPOSTA_H

#include <ostream>
#include <string>
#include <vector>

#include "comum/comum.h"

namespace quadro {

// Limite do enunciado: |di| > 0,4 cm pode causar danos
const double LIMITE_CM = 0.4;

// Um método do quadro: gaussJacobi ou gaussSeidel
using Metodo = Resultado (*)(const Entrada&);

// Um caso de teste (um arquivo de dados/casos/)
struct Caso {
    std::string nome;  // nome do arquivo, sem pasta e sem ".txt"
    Entrada     entrada;
};

// Uma linha do quadro: um caso resolvido por um método
struct Linha {
    std::string caso;
    int         n = 0;
    double      eps = 0.0;
    Matriz      A;                      // dados de entrada do caso (para exibir no quadro)
    Vetor       b;
    Resultado   resultado;              // A^-1, d, iterações (saída do método)
    int         totalIteracoes = 0;     // soma das iterações das n colunas
    double      erroInversa = 0.0;      // max |(A·A^-1 - I)ij|
    double      residuo = 0.0;          // max |(A·d - b)i|
    double      maxDeslocamento = 0.0;  // max |di|
    int         parteCritica = 0;       // i (1..n) de max |di|
    bool        danos = false;          // max |di| > LIMITE_CM
    bool        criterioLinhas = false; // A diagonal estritamente dominante
    double      betaMax = 0.0;          // max beta_i (Sassenfeld)
    bool        criterioSassenfeld = false;

    // Calibração (checarCalibracao, do módulo convergencia/): só no sistema padrão
    bool        sistemaPadrao = false;      // A e b são os do enunciado?
    double      erroDExato = 0.0;           // max |d - d_exato|
    double      erroInversaExata = 0.0;     // max |A^-1 - A^-1_exata|
    bool        calibracaoAprovada = false; // todos os erros <= TOL_CALIBRACAO
};

// Tolerância da calibração. O critério de parada (eps = 1e-4) mede a variação
// entre iterações, não o erro real; por isso a tolerância é uma ordem acima.
const double TOL_CALIBRACAO = 1e-3;

// Quadro completo: linhas agrupadas por método (ordem dos métodos recebidos)
struct Quadro {
    std::vector<std::string>        metodos;  // nomes, na ordem
    std::vector<std::vector<Linha>> linhas;   // linhas[m][c] = método m, caso c
};

// Lê um caso no formato de dados/README.md:  n / A (n linhas) / b / eps
bool lerCaso(const std::string& arquivo, Caso& caso, std::string& erro);

// Lê a lista de casos (um caminho de arquivo por linha; linhas vazias ou
// começando com '#' são ignoradas). Caminhos relativos à pasta da lista.
bool lerListaDeCasos(const std::string& arquivoLista, std::vector<Caso>& casos,
                     std::string& erro);

// Resolve um caso com um método e calcula as colunas de verificação
Linha resolver(const Caso& caso, Metodo metodo);

// Resolve todos os casos com todos os métodos
Quadro montar(const std::vector<Caso>& casos, const std::vector<Metodo>& metodos);

// Texto da coluna "situação": seguro / DANOS (di) / NAO CONVERGIU
std::string situacao(const Linha& l);

// Quadro em texto alinhado (terminal / demo ao vivo)
void imprimir(std::ostream& out, const Quadro& q);

// Quadro em Markdown (para colar nos slides)
void exportarMarkdown(std::ostream& out, const Quadro& q);

// Quadro em CSV, separador ';' e vírgula decimal (abre direto no Excel pt-BR)
bool exportarCSV(const std::string& arquivo, const Quadro& q);

}  // namespace quadro

#endif  // QUADRO_RESPOSTA_H

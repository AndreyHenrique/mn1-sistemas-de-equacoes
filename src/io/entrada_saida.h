// =============================================================================
// entrada_saida.h — Leitura (teclado e arquivo), validação e impressão
//
// Os números aceitam vírgula ou ponto decimal.
// =============================================================================
#ifndef ENTRADA_SAIDA_H
#define ENTRADA_SAIDA_H

#include <istream>
#include <ostream>
#include <string>

#include "comum/comum.h"

namespace io {

// Texto para número ("0,5", "1e-4"). Falha se sobrar texto ou o valor não for finito.
bool paraNumero(const std::string& texto, double& valor);

// n > 0, dimensões de A e b, valores finitos e eps > 0.
// A diagonal nula fica por conta dos métodos iterativos.
bool validar(const Entrada& e, std::string& erro);

// Lê n / A / b / eps (formato de dados/README.md) e valida.
bool lerArquivo(const std::string& caminho, Entrada& e, std::string& erro);

// Lê pelo teclado e repete o pedido se a linha for inválida.
// Devolve false se a entrada acabar antes do fim.
bool lerTeclado(std::istream& in, std::ostream& out, Entrada& e);

// "2.2e-4" (o %e do MinGW imprime "2.2e-004")
std::string cientifico(double valor);

// [A], {b} e eps
void imprimirEntrada(std::ostream& out, const Entrada& e);

// Uma linha de texto por linha da matriz
void imprimirMatriz(std::ostream& out, const Matriz& M, int casas = 5, const std::string& recuo = "  ");

// A^-1, {d} (com '*' em |di| > 0,4 cm) e iterações por coluna; se não convergiu, o motivo.
void imprimirResultado(std::ostream& out, const Resultado& r);

}  // namespace io

#endif  // ENTRADA_SAIDA_H

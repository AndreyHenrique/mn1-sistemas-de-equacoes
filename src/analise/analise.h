// =============================================================================
// analise.h — Algum |di| passa de 0,4 cm?
//
//   analise::Diagnostico dg = analise::analisar(entrada, resultado);
//   analise::imprimir(std::cout, dg);
// =============================================================================
#ifndef ANALISE_H
#define ANALISE_H

#include <ostream>
#include <string>
#include <vector>

#include "comum/comum.h"

namespace analise {

// |di| > 0,4 cm pode causar danos
const double LIMITE_CM = 0.4;

// Parte que passou do limite
struct Parte {
    int    indice = 0;          // i (1..n)
    double deslocamento = 0.0;  // di (com sinal)
    double excesso = 0.0;       // |di| - LIMITE_CM
};

struct Diagnostico {
    bool               valido = false;  // false se o método não convergiu
    std::string        motivo;          // explica quando valido == false
    bool               danos = false;   // algum |di| > LIMITE_CM
    double             maxAbs = 0.0;    // max |di|
    int                parteCritica = 0;  // i (1..n) de max |di|
    std::vector<Parte> acima;           // todas as partes com |di| > LIMITE_CM
};

Diagnostico analisar(const Entrada& e, const Resultado& r);

void imprimir(std::ostream& out, const Diagnostico& dg);

}  // namespace analise

#endif  // ANALISE_H

// =============================================================================
// analise.cpp
// =============================================================================
#include "analise/analise.h"

#include <cmath>
#include <cstdio>

namespace analise {

Diagnostico analisar(const Entrada& e, const Resultado& r) {
    Diagnostico dg;
    if (!r.ok) {
        dg.motivo = "o metodo nao convergiu: " + r.erro;
        return dg;
    }
    if (static_cast<int>(r.d.size()) != e.n || e.n <= 0) {
        dg.motivo = "d nao tem n termos";
        return dg;
    }

    dg.valido = true;
    for (int i = 0; i < e.n; ++i) {
        const double modulo = std::fabs(r.d[i]);
        if (modulo > dg.maxAbs) {
            dg.maxAbs = modulo;
            dg.parteCritica = i + 1;
        }
        if (modulo > LIMITE_CM) {
            Parte p;
            p.indice = i + 1;
            p.deslocamento = r.d[i];
            p.excesso = modulo - LIMITE_CM;
            dg.acima.push_back(p);
        }
    }
    dg.danos = !dg.acima.empty();
    return dg;
}

static std::string num(double v, const char* fmt = "%.5f") {
    char buf[64];
    std::snprintf(buf, sizeof buf, fmt, v);
    return buf;
}

void imprimir(std::ostream& out, const Diagnostico& dg) {
    out << "Analise do movimento (danos se |di| > " << num(LIMITE_CM, "%g") << " cm)\n";
    if (!dg.valido) {
        out << "  Nao foi possivel analisar: " << dg.motivo << "\n";
        return;
    }
    out << "  max |di| = " << num(dg.maxAbs) << " cm (d" << dg.parteCritica << ")\n";
    for (std::size_t k = 0; k < dg.acima.size(); ++k)
        out << "  d" << dg.acima[k].indice << " = " << num(dg.acima[k].deslocamento)
            << " cm passa do limite por " << num(dg.acima[k].excesso) << " cm\n";
    if (dg.danos)
        out << "  -> PODEM OCORRER DANOS\n";
    else
        out << "  -> seguro: nenhum deslocamento passa de " << num(LIMITE_CM, "%g") << " cm (folga de "
            << num(LIMITE_CM - dg.maxAbs) << " cm)\n";
}

}  // namespace analise

// =============================================================================
// metodos_iterativos.cpp — Implementação da infraestrutura comum
// =============================================================================
#include "metodos/metodos_iterativos.h"

#include <algorithm>
#include <cmath>
#include <sstream>

namespace iterativo {

bool validarEntrada(const Entrada& e, std::string& erro) {
    if (e.n <= 0) {
        erro = "n deve ser maior que zero";
        return false;
    }
    if (static_cast<int>(e.A.size()) != e.n) {
        erro = "a matriz A deve ter n linhas";
        return false;
    }
    for (int i = 0; i < e.n; ++i) {
        if (static_cast<int>(e.A[i].size()) != e.n) {
            std::ostringstream msg;
            msg << "a linha " << (i + 1) << " de A deve ter n colunas";
            erro = msg.str();
            return false;
        }
    }
    if (static_cast<int>(e.b.size()) != e.n) {
        erro = "o vetor b deve ter n termos";
        return false;
    }
    if (!(e.eps > 0.0)) {
        erro = "a precisao eps deve ser maior que zero";
        return false;
    }
    if (e.maxIter <= 0) {
        erro = "o limite de iteracoes deve ser maior que zero";
        return false;
    }
    for (int i = 0; i < e.n; ++i) {
        if (e.A[i][i] == 0.0) {
            std::ostringstream msg;
            msg << "elemento da diagonal A[" << (i + 1) << "][" << (i + 1)
                << "] e nulo: o metodo iterativo nao pode ser aplicado sem reordenar as equacoes";
            erro = msg.str();
            return false;
        }
    }
    return true;
}

Vetor chuteInicial(const Matriz& A, const Vetor& c) {
    const std::size_t n = A.size();
    Vetor x0(n);
    for (std::size_t i = 0; i < n; ++i) x0[i] = c[i] / A[i][i];
    return x0;
}

double distanciaRelativa(const Vetor& atual, const Vetor& anterior) {
    double maxDif = 0.0;
    double maxAtual = 0.0;
    for (std::size_t i = 0; i < atual.size(); ++i) {
        maxDif = std::max(maxDif, std::fabs(atual[i] - anterior[i]));
        maxAtual = std::max(maxAtual, std::fabs(atual[i]));
    }
    // Se o vetor atual é todo nulo, a distância relativa não existe: usa a absoluta.
    return (maxAtual == 0.0) ? maxDif : maxDif / maxAtual;
}

static bool todosFinitos(const Vetor& v) {
    for (std::size_t i = 0; i < v.size(); ++i)
        if (!std::isfinite(v[i])) return false;
    return true;
}

SolucaoSistema resolverSistema(const Matriz& A, const Vetor& c, double eps, int maxIter,
                               const Passo& passo) {
    SolucaoSistema sol;
    Vetor x = chuteInicial(A, c);
    sol.historico.push_back(x);

    for (int k = 1; k <= maxIter; ++k) {
        Vetor novo = passo(A, c, x);
        sol.iteracoes = k;
        sol.historico.push_back(novo);

        if (!todosFinitos(novo)) {
            sol.x = novo;
            sol.erro = "divergiu (valores infinitos/NaN)";
            return sol;
        }

        const double dist = distanciaRelativa(novo, x);
        sol.distancias.push_back(dist);
        x = novo;

        if (dist < eps) {
            sol.x = x;
            sol.convergiu = true;
            return sol;
        }
    }

    sol.x = x;
    std::ostringstream msg;
    msg << "nao convergiu em " << maxIter << " iteracoes";
    sol.erro = msg.str();
    return sol;
}

Resultado calcularInversaESolucao(const Entrada& e, const std::string& nomeMetodo,
                                  const Passo& passo) {
    Resultado r;
    r.metodo = nomeMetodo;

    std::string erro;
    if (!validarEntrada(e, erro)) {
        r.ok = false;
        r.erro = erro;
        return r;
    }

    const int n = e.n;
    r.Ainv.assign(n, Vetor(n, 0.0));
    r.iterPorColuna.assign(n, 0);

    // Coluna j de A^-1 é a solução de A * x = e_j
    for (int j = 0; j < n; ++j) {
        Vetor ej(n, 0.0);
        ej[j] = 1.0;

        SolucaoSistema sol = resolverSistema(e.A, ej, e.eps, e.maxIter, passo);
        r.iterPorColuna[j] = sol.iteracoes;
        for (int i = 0; i < n; ++i) r.Ainv[i][j] = sol.x[i];

        if (!sol.convergiu && r.ok) {  // guarda o primeiro problema encontrado
            std::ostringstream msg;
            msg << "coluna " << (j + 1) << " de A^-1: " << sol.erro;
            r.ok = false;
            r.erro = msg.str();
        }
    }

    // d = A^-1 * b (só faz sentido se a inversa convergiu)
    if (r.ok) r.d = multiplica(r.Ainv, e.b);
    return r;
}

}  // namespace iterativo

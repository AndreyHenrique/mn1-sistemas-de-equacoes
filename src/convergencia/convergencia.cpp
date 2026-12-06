#include "convergencia.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <ostream>
#include <stdexcept>

namespace {

const double TOL_DIAG = 1e-12;
const double INF = std::numeric_limits<double>::infinity();
const double NAN_ = std::numeric_limits<double>::quiet_NaN();

void validarQuadrada(const Matriz& A, const char* quem)
{
    if (A.empty())
        throw std::invalid_argument(std::string(quem) + ": matriz vazia");
    for (const Vetor& linha : A)
        if (linha.size() != A.size())
            throw std::invalid_argument(std::string(quem) + ": a matriz nao e quadrada");
}

double maximo(const Vetor& v)
{
    double m = 0.0;
    for (double x : v) m = std::max(m, x);
    return m;
}

bool iguais(double x, double y, double tol) { return std::abs(x - y) <= tol; }

} 


// Criterios de convergencia

CriterioLinhas criterioLinhas(const Matriz& A)
{
    validarQuadrada(A, "criterioLinhas");
    const size_t n = A.size();

    CriterioLinhas c;
    c.diagonal.assign(n, 0.0);
    c.somaFora.assign(n, 0.0);
    c.dominante.assign(n, false);
    c.satisfeito = true;

    for (size_t i = 0; i < n; ++i) {
        c.diagonal[i] = std::abs(A[i][i]);
        for (size_t j = 0; j < n; ++j)
            if (j != i) c.somaFora[i] += std::abs(A[i][j]);

        c.dominante[i] = c.diagonal[i] > c.somaFora[i]; 
        if (!c.dominante[i]) c.satisfeito = false;
    }
    return c;
}

CriterioSassenfeld criterioSassenfeld(const Matriz& A)
{
    validarQuadrada(A, "criterioSassenfeld");
    const size_t n = A.size();

    CriterioSassenfeld c;
    c.beta.assign(n, 0.0);

    for (size_t i = 0; i < n; ++i) {
        if (std::abs(A[i][i]) < TOL_DIAG) { c.beta[i] = INF; continue; }

        double soma = 0.0;
        for (size_t j = 0; j < n; ++j) {
            if (j == i || A[i][j] == 0.0) continue;      // evita 0 * infinito
            soma += std::abs(A[i][j]) * (j < i ? c.beta[j] : 1.0);
        }
        c.beta[i] = soma / std::abs(A[i][i]);
    }

    c.maximo = maximo(c.beta);
    c.satisfeito = c.maximo < 1.0;
    return c;
}

void imprimirCriterios(std::ostream& os, const Matriz& A)
{
    const CriterioLinhas     L = criterioLinhas(A);
    const CriterioSassenfeld S = criterioSassenfeld(A);

    const std::string linha(66, '-');
    os << "Criterios de convergencia\n" << linha << "\n";
    os << std::left << std::setw(8) << "linha" << std::setw(12) << "|a_ii|" << std::setw(16) << "soma |a_ij|"
       << std::setw(14) << "|a_ii| > soma" << "beta_i\n" << linha << "\n";

    os << std::fixed << std::setprecision(6);
    for (size_t i = 0; i < A.size(); ++i)
        os << std::left << std::setw(8) << i + 1 << std::setw(12) << L.diagonal[i] << std::setw(16) << L.somaFora[i]
           << std::setw(14) << (L.dominante[i] ? "sim" : "nao") << S.beta[i] << "\n";

    os << linha << "\n" << "beta = max(beta_i) = " << S.maximo << "\n" << linha << "\n";

    os << "Criterio das linhas:  " << (L.satisfeito ? "satisfeito (|a_ii| > soma |a_ij| em todas as linhas): Jacobi e Seidel convergem"
                                                   : "Não satisfeito: nao garante Jacobi nem Seidel") << "\n";
    os << "Criterio Sassenfeld:  " << (S.satisfeito ? "satisfeito (beta < 1): Seidel converge"
                                                   : "Não satisfeito: nao garante Seidel") << "\n";
    os << "(Sao condicoes suficientes: nao satisfazer nao prova que o metodo diverge.)\n";
}


// Verificação dos resultados
double erroMaximoInversa(const Matriz& A, const Matriz& Ainv)
{
    validarQuadrada(A, "erroMaximoInversa");
    validarQuadrada(Ainv, "erroMaximoInversa");
    if (Ainv.size() != A.size())
        throw std::invalid_argument("erroMaximoInversa: A e Ainv com tamanhos diferentes");

    const size_t n = A.size();
    double erro = 0.0;
    for (size_t i = 0; i < n; ++i)
        for (size_t j = 0; j < n; ++j) {
            double p = 0.0;
            for (size_t k = 0; k < n; ++k) p += A[i][k] * Ainv[k][j];
            erro = std::max(erro, std::abs(p - (i == j ? 1.0 : 0.0)));
        }
    return erro;
}

double residuoMaximo(const Matriz& A, const Vetor& d, const Vetor& b)
{
    validarQuadrada(A, "residuoMaximo");
    if (d.size() != A.size() || b.size() != A.size())
        throw std::invalid_argument("residuoMaximo: tamanhos de A, d e b incompativeis");

    const size_t n = A.size();
    double res = 0.0;
    for (size_t i = 0; i < n; ++i) {
        double s = 0.0;
        for (size_t j = 0; j < n; ++j) s += A[i][j] * d[j];
        res = std::max(res, std::abs(s - b[i]));
    }
    return res;
}

// Calibração

Matriz matrizPadrao() { return {{5, 3, 1}, {5, 6, 1}, {1, 6, 7}}; }
Vetor  bPadrao()      { return {1, 2, 3}; }

Matriz inversaExataPadrao()
{
    return {{ 6.0 / 17, -5.0 / 34, -1.0 / 34},
            {-1.0 / 3,   1.0 / 3,   0.0     },
            { 4.0 / 17, -9.0 / 34,  5.0 / 34}};
}

Vetor deslocamentosExatosPadrao() { return {-1.0 / 34, 1.0 / 3, 5.0 / 34}; }

bool ehSistemaPadrao(const Entrada& e)
{
    const Matriz Ap = matrizPadrao();
    const Vetor  bp = bPadrao();

    if (e.A.size() != Ap.size() || e.b.size() != bp.size()) return false;
    for (size_t i = 0; i < Ap.size(); ++i) {
        if (e.A[i].size() != Ap.size() || !iguais(e.b[i], bp[i], 1e-12)) return false;
        for (size_t j = 0; j < Ap.size(); ++j)
            if (!iguais(e.A[i][j], Ap[i][j], 1e-12)) return false;
    }
    return true;
}

Calibracao checarCalibracao(const Entrada& e, const Resultado& r, double tolerancia)
{
    Calibracao c;
    c.ehSistemaPadrao = ehSistemaPadrao(e);
    c.erroInversaExata = c.erroDExato = c.erroAAinv = c.residuo = c.erroDConsistente = NAN_;

    // O método avisou falha, ou devolveu dimensões incoerentes: não há o que conferir
    const size_t n = e.A.size();
    bool dimensoesOk = n > 0 && e.b.size() == n && r.Ainv.size() == n && r.d.size() == n;
    for (size_t i = 0; dimensoesOk && i < n; ++i)
        dimensoesOk = e.A[i].size() == n && r.Ainv[i].size() == n;

    if (!r.ok) { c.motivo = "o metodo reportou falha: " + r.erro; return c; }
    if (!dimensoesOk) { c.motivo = "dimensoes de A, b, Ainv e d incoerentes"; return c; }
    c.metodoOk = true;

    // Verificações gerais
    c.erroAAinv = erroMaximoInversa(e.A, r.Ainv);
    c.residuo   = residuoMaximo(e.A, r.d, e.b);

    c.erroDConsistente = 0.0;
    for (size_t i = 0; i < n; ++i) {
        double s = 0.0;
        for (size_t j = 0; j < n; ++j) s += r.Ainv[i][j] * e.b[j];
        c.erroDConsistente = std::max(c.erroDConsistente, std::abs(r.d[i] - s));
    }

    c.verificacaoOk = c.erroAAinv <= tolerancia && c.residuo <= tolerancia && c.erroDConsistente <= tolerancia;

    if (!c.ehSistemaPadrao) {
        c.motivo = "o sistema lido nao e o padrao do enunciado: so a verificacao geral foi feita";
        return c;
    }

    // Comparação com a solução exata do sistema padrão
    const Matriz Ex = inversaExataPadrao();
    const Vetor  dx = deslocamentosExatosPadrao();

    c.erroInversaExata = 0.0;
    for (size_t i = 0; i < n; ++i)
        for (size_t j = 0; j < n; ++j)
            c.erroInversaExata = std::max(c.erroInversaExata, std::abs(r.Ainv[i][j] - Ex[i][j]));

    c.erroDExato = 0.0;
    for (size_t i = 0; i < n; ++i)
        c.erroDExato = std::max(c.erroDExato, std::abs(r.d[i] - dx[i]));

    c.aprovada = c.verificacaoOk && c.erroInversaExata <= tolerancia && c.erroDExato <= tolerancia;
    if (!c.aprovada) c.motivo = "algum erro ficou acima da tolerancia";
    return c;
}

void imprimirCalibracao(std::ostream& os, const Resultado& r, const Calibracao& c, double tolerancia)
{
    os << "Calibracao | " << r.metodo << " | tolerancia = " << std::scientific << std::setprecision(1) << tolerancia << "\n";
    if (!c.metodoOk) {
        os << "  Nao verificada: " << c.motivo << "\n";
        return;
    }

    os << std::scientific << std::setprecision(3);
    if (c.ehSistemaPadrao) {
        os << "  max|Ainv - Ainv_exata| = " << c.erroInversaExata << "\n";
        os << "  max|d - d_exato|       = " << c.erroDExato << "\n";
    }
    os << "  max|A*Ainv - I|        = " << c.erroAAinv << "\n";
    os << "  max|A*d - b|           = " << c.residuo << "\n";
    os << "  max|d - Ainv*b|        = " << c.erroDConsistente << "\n";

    if (c.ehSistemaPadrao)
        os << "  Resultado: " << (c.aprovada ? "APROVADA" : "REPROVADA") << (c.aprovada ? "" : " (" + c.motivo + ")") << "\n";
    else
        os << "  Verificacao geral: " << (c.verificacaoOk ? "OK" : "FALHOU") << " (" << c.motivo << ")\n";
}
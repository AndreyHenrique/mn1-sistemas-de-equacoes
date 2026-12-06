// =============================================================================
// teste_seidel.cpp — Testes do módulo Gauss-Seidel (Guilherme)
//
// Compilar e rodar (na raiz do projeto):
//   mingw32-make teste-seidel        (Windows)   ou   make teste-seidel   (Linux)
//   ou, sem make:
//   g++ -std=c++11 -Wall -Wextra -O2 -Isrc -o build/teste_seidel testes/teste_seidel.cpp
//       testes/stub_multiplica.cpp src/metodos/gauss_seidel.cpp src/metodos/gauss_jacobi.cpp
//       src/metodos/metodos_iterativos.cpp
//   (tudo em uma linha só)
//   ./build/teste_seidel
//
// Devolve código 0 se todos os testes passarem.
// =============================================================================
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>

#include "comum/comum.h"
#include "metodos/gauss_jacobi.h"
#include "metodos/gauss_seidel.h"

static int falhas = 0;

static void verificar(bool condicao, const std::string& descricao) {
    std::printf("  [%s] %s\n", condicao ? " OK " : "FALHA", descricao.c_str());
    if (!condicao) ++falhas;
}

static bool perto(double a, double b, double tol) { return std::fabs(a - b) <= tol; }

static void imprimirMatriz(const char* nome, const Matriz& M) {
    std::printf("  %s =\n", nome);
    for (std::size_t i = 0; i < M.size(); ++i) {
        std::printf("    [");
        for (std::size_t j = 0; j < M[i].size(); ++j) std::printf(" %10.6f", M[i][j]);
        std::printf(" ]\n");
    }
}

static void imprimirVetor(const char* nome, const Vetor& v) {
    std::printf("  %s = (", nome);
    for (std::size_t i = 0; i < v.size(); ++i) std::printf("%s%.6f", i ? "; " : "", v[i]);
    std::printf(")\n");
}

static Entrada entradaCalibracao(double eps) {
    Entrada e;
    e.n = 3;
    e.A = {{5, 3, 1}, {5, 6, 1}, {1, 6, 7}};
    e.b = {1, 2, 3};
    e.eps = eps;
    e.maxIter = 1000;
    return e;
}

// ---------------------------------------------------------------------------
static void testeCalibracao() {
    std::printf("\n== Calibracao (matriz padrao do enunciado, eps = 1e-4) ==\n");
    Resultado r = gaussSeidel(entradaCalibracao(1e-4));

    verificar(r.ok, "metodo terminou sem erro");
    verificar(r.metodo == "Gauss-Seidel", "nome do metodo");
    if (!r.ok) return;

    imprimirMatriz("A^-1", r.Ainv);
    imprimirVetor("d", r.d);
    std::printf("  iteracoes por coluna = %d / %d / %d\n", r.iterPorColuna[0],
                r.iterPorColuna[1], r.iterPorColuna[2]);

    // Solução exata: d = (-1/34, 1/3, 5/34)
    const double tol = 1e-3;
    verificar(perto(r.d[0], -1.0 / 34, tol), "d1 ~ -0.02941");
    verificar(perto(r.d[1], 1.0 / 3, tol), "d2 ~  0.33333");
    verificar(perto(r.d[2], 5.0 / 34, tol), "d3 ~  0.14706");

    // A^-1 exata
    const double exata[3][3] = {{6.0 / 17, -5.0 / 34, -1.0 / 34},
                                {-1.0 / 3, 1.0 / 3, 0.0},
                                {4.0 / 17, -9.0 / 34, 5.0 / 34}};
    bool inversaOk = true;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) inversaOk = inversaOk && perto(r.Ainv[i][j], exata[i][j], tol);
    verificar(inversaOk, "A^-1 confere com a inversa exata");

    // A * A^-1 ~ I
    Matriz I = multiplica(entradaCalibracao(1e-4).A, r.Ainv);
    double erroMax = 0.0;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) erroMax = std::max(erroMax, std::fabs(I[i][j] - (i == j)));
    std::printf("  erro maximo de A*A^-1 - I = %.2e\n", erroMax);
    verificar(erroMax < 1e-3, "A * A^-1 ~ I");

    // Contagem de iterações esperada com as regras combinadas (x0 = c/diag, parada relativa)
    verificar(r.iterPorColuna[0] == 14 && r.iterPorColuna[1] == 13 && r.iterPorColuna[2] == 4,
              "iteracoes por coluna = 14 / 13 / 4");

    double maior = 0.0;
    for (std::size_t i = 0; i < r.d.size(); ++i) maior = std::max(maior, std::fabs(r.d[i]));
    std::printf("  max |d_i| = %.4f cm -> %s\n", maior,
                maior > 0.4 ? "PASSA de 0,4 cm" : "abaixo de 0,4 cm");
    verificar(maior < 0.4, "calibracao: nenhum deslocamento passa de 0,4 cm");
}

static void testeContraJacobi() {
    std::printf("\n== Seidel x Jacobi na calibracao ==\n");
    Resultado s = gaussSeidel(entradaCalibracao(1e-4));
    Resultado j = gaussJacobi(entradaCalibracao(1e-4));
    verificar(s.ok && j.ok, "os dois rodaram");
    if (!s.ok || !j.ok) return;

    bool menos = true, mesmoD = true;
    for (int c = 0; c < 3; ++c) menos = menos && s.iterPorColuna[c] < j.iterPorColuna[c];
    for (int i = 0; i < 3; ++i) mesmoD = mesmoD && perto(s.d[i], j.d[i], 1e-3);
    verificar(menos, "Seidel gasta menos iteracoes que Jacobi em todas as colunas");
    verificar(mesmoD, "os dois chegam ao mesmo d (dentro de 1e-3)");
}

static void testePassoUsaValoresNovos() {
    std::printf("\n== Um passo de Seidel usa os valores ja atualizados ==\n");
    // A = [[2,1],[1,2]], c = (3,3), x(0) = (0,0)
    //   Seidel: x1 = 3/2 = 1.5 ; x2 = (3 - 1*1.5)/2 = 0.75   (usa x1 novo)
    //   Jacobi: x1 = 1.5       ; x2 = (3 - 1*0)/2   = 1.5    (usa x1 antigo)
    Matriz A = {{2, 1}, {1, 2}};
    Vetor c = {3, 3}, x0 = {0, 0};
    Vetor xs = seidel::passo(A, c, x0);
    Vetor xj = jacobi::passo(A, c, x0);
    imprimirVetor("Seidel", xs);
    imprimirVetor("Jacobi", xj);
    verificar(perto(xs[0], 1.5, 1e-12) && perto(xs[1], 0.75, 1e-12), "Seidel: x(1) = (1.5; 0.75)");
    verificar(perto(xj[0], 1.5, 1e-12) && perto(xj[1], 1.5, 1e-12), "Jacobi: x(1) = (1.5; 1.5)");
    verificar(perto(x0[0], 0, 0) && perto(x0[1], 0, 0), "o passo nao altera x(k) recebido");
}

static void testePrecisaoMaisFina() {
    std::printf("\n== Precisao mais fina melhora o resultado ==\n");
    Resultado grosso = gaussSeidel(entradaCalibracao(1e-3));
    Resultado fino = gaussSeidel(entradaCalibracao(1e-8));
    verificar(grosso.ok && fino.ok, "os dois rodaram");
    if (!grosso.ok || !fino.ok) return;
    double eGrosso = std::fabs(grosso.d[1] - 1.0 / 3), eFino = std::fabs(fino.d[1] - 1.0 / 3);
    std::printf("  erro em d2: eps=1e-3 -> %.2e | eps=1e-8 -> %.2e\n", eGrosso, eFino);
    verificar(eFino < eGrosso, "erro diminui com eps menor");
    verificar(fino.iterPorColuna[0] > grosso.iterPorColuna[0], "gasta mais iteracoes");
}

static void testeHistorico() {
    std::printf("\n== Historico das iteracoes (coluna 1 de A^-1, primeiras 5) ==\n");
    Entrada e = entradaCalibracao(1e-4);
    iterativo::SolucaoSistema s = seidel::resolverSistema(e.A, {1, 0, 0}, e.eps, e.maxIter);
    for (std::size_t k = 0; k < s.historico.size() && k < 5; ++k) {
        std::printf("  k=%d  x = (%9.6f; %9.6f; %9.6f)", (int)k, s.historico[k][0], s.historico[k][1],
                    s.historico[k][2]);
        if (k >= 1) std::printf("  dist = %.4f", s.distancias[k - 1]);
        std::printf("\n");
    }
    verificar(s.convergiu, "convergiu");
    verificar(s.historico.size() == static_cast<std::size_t>(s.iteracoes) + 1,
              "historico tem x(0)..x(k)");
    verificar(s.distancias.size() == static_cast<std::size_t>(s.iteracoes),
              "uma distancia por iteracao");
}

static void testeSistemaDiagonal() {
    std::printf("\n== Matriz diagonal converge em 1 iteracao ==\n");
    Entrada e;
    e.n = 2;
    e.A = {{2, 0}, {0, 4}};
    e.b = {2, 8};
    Resultado r = gaussSeidel(e);
    verificar(r.ok, "terminou sem erro");
    if (!r.ok) return;
    verificar(perto(r.d[0], 1, 1e-12) && perto(r.d[1], 2, 1e-12), "d = (1; 2)");
    verificar(r.iterPorColuna[0] == 1 && r.iterPorColuna[1] == 1, "1 iteracao por coluna");
}

static void testeAcimaDoLimite() {
    std::printf("\n== Caso com deslocamento acima de 0,4 cm ==\n");
    // A diagonalmente dominante; A^-1 * b = (1; 1) > 0,4
    Entrada e;
    e.n = 2;
    e.A = {{4, 1}, {1, 4}};
    e.b = {5, 5};
    e.eps = 1e-8;
    Resultado r = gaussSeidel(e);
    verificar(r.ok, "terminou sem erro");
    if (!r.ok) return;
    imprimirVetor("d", r.d);
    double maior = std::max(std::fabs(r.d[0]), std::fabs(r.d[1]));
    verificar(perto(r.d[0], 1, 1e-6) && perto(r.d[1], 1, 1e-6), "d ~ (1; 1)");
    verificar(maior > 0.4, "max |d_i| > 0,4 cm");
}

static void testeErros() {
    std::printf("\n== Tratamento de erros ==\n");

    Entrada diagNula;
    diagNula.n = 2;
    diagNula.A = {{0, 1}, {1, 1}};
    diagNula.b = {1, 1};
    Resultado r1 = gaussSeidel(diagNula);
    std::printf("  diagonal nula -> \"%s\"\n", r1.erro.c_str());
    verificar(!r1.ok, "diagonal nula e rejeitada");

    Entrada diverge;  // Seidel nao converge para esta matriz
    diverge.n = 2;
    diverge.A = {{1, 2}, {3, 1}};
    diverge.b = {1, 1};
    diverge.maxIter = 200;
    Resultado r2 = gaussSeidel(diverge);
    std::printf("  matriz divergente -> \"%s\"\n", r2.erro.c_str());
    verificar(!r2.ok, "divergencia e detectada");
    verificar(r2.d.empty(), "d nao e calculado quando a inversa falha");

    Entrada dimErrada;
    dimErrada.n = 3;
    dimErrada.A = {{1, 0}, {0, 1}};
    dimErrada.b = {1, 1};
    Resultado r3 = gaussSeidel(dimErrada);
    std::printf("  dimensao errada -> \"%s\"\n", r3.erro.c_str());
    verificar(!r3.ok, "dimensao errada e rejeitada");

    Entrada epsInvalido = entradaCalibracao(0.0);
    Resultado r4 = gaussSeidel(epsInvalido);
    std::printf("  eps = 0 -> \"%s\"\n", r4.erro.c_str());
    verificar(!r4.ok, "eps <= 0 e rejeitado");
}

int main() {
    std::printf("Testes do modulo Gauss-Seidel\n");
    testeCalibracao();
    testeContraJacobi();
    testePassoUsaValoresNovos();
    testePrecisaoMaisFina();
    testeHistorico();
    testeSistemaDiagonal();
    testeAcimaDoLimite();
    testeErros();

    std::printf("\n%s (%d falha%s)\n", falhas ? "HA FALHAS" : "TODOS OS TESTES PASSARAM", falhas,
                falhas == 1 ? "" : "s");
    return falhas ? 1 : 0;
}

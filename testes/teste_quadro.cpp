// =============================================================================
// teste_quadro.cpp — Testes do módulo Quadro resposta (David)
//
// Compilar e rodar (na raiz do projeto):
//   mingw32-make teste-quadro        (Windows)   ou   make teste-quadro   (Linux)
//   ou, sem make:
//   g++ -std=c++11 -Wall -Wextra -O2 -Isrc -o build/teste_quadro testes/teste_quadro.cpp
//       testes/stub_multiplica.cpp src/quadro/quadro_resposta.cpp src/convergencia/convergencia.cpp
//       src/metodos/gauss_jacobi.cpp src/metodos/gauss_seidel.cpp src/metodos/metodos_iterativos.cpp
//   (tudo em uma linha só)
//   ./build/teste_quadro
//
// Para ver SÓ o quadro (sem as verificações):  make quadro
//   (ou ./build/teste_quadro --quadro)
//
// Além de testar, imprime o quadro resposta de todos os casos de dados/casos/
// e grava build/quadro_resposta.md (para os slides) e build/quadro_resposta.csv.
//
// Devolve código 0 se todos os testes passarem.
// =============================================================================
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#include "comum/comum.h"
#include "quadro/quadro_resposta.h"

static int falhas = 0;

static void verificar(bool condicao, const std::string& descricao) {
    std::printf("  [%s] %s\n", condicao ? " OK " : "FALHA", descricao.c_str());
    if (!condicao) ++falhas;
}

static bool perto(double a, double b, double tol) { return std::fabs(a - b) <= tol; }

static const char* LISTA = "dados/casos/casos.txt";

static const quadro::Caso* acharCaso(const std::vector<quadro::Caso>& casos, const std::string& nome) {
    for (std::size_t i = 0; i < casos.size(); ++i)
        if (casos[i].nome == nome) return &casos[i];
    return nullptr;
}

// ---------------------------------------------------------------------------
static void testeLeitura(std::vector<quadro::Caso>& casos) {
    std::printf("\n== Leitura dos casos ==\n");
    std::string erro;
    bool ok = quadro::lerListaDeCasos(LISTA, casos, erro);
    verificar(ok, std::string("lista lida: ") + (ok ? LISTA : erro));
    verificar(casos.size() == 8, "8 casos listados");

    const quadro::Caso* c = acharCaso(casos, "c01_calibracao");
    verificar(c != nullptr, "caso c01_calibracao encontrado");
    if (c) {
        const Entrada& e = c->entrada;
        verificar(e.n == 3 && e.A[1][1] == 6 && e.A[2][0] == 1, "A da calibracao lida certo");
        verificar(e.b[2] == 3 && perto(e.eps, 1e-4, 1e-12), "b e eps da calibracao lidos certo");
    }

    quadro::Caso x;
    verificar(!quadro::lerCaso("dados/casos/nao_existe.txt", x, erro), "arquivo inexistente da erro");
}

// ---------------------------------------------------------------------------
static void testeCalibracao(const std::vector<quadro::Caso>& casos) {
    std::printf("\n== Calibracao (matriz padrao do enunciado) ==\n");
    const quadro::Caso* c01 = acharCaso(casos, "c01_calibracao");
    if (!c01) return;

    quadro::Linha j = quadro::resolver(*c01, gaussJacobi);
    quadro::Linha s = quadro::resolver(*c01, gaussSeidel);

    const double exato[3] = {-1.0 / 34, 1.0 / 3, 5.0 / 34};
    for (int m = 0; m < 2; ++m) {
        const quadro::Linha& l = m ? s : j;
        const std::string nome = l.resultado.metodo + ": ";
        verificar(l.resultado.ok, nome + "converge");
        if (!l.resultado.ok) continue;
        bool dOk = true;
        for (int i = 0; i < 3; ++i) dOk = dOk && perto(l.resultado.d[i], exato[i], 1e-3);
        verificar(dOk, nome + "d = (-1/34; 1/3; 5/34)");
        verificar(l.erroInversa < 1e-3 && l.residuo < 1e-3, nome + "erro de A*A^-1 e residuo pequenos");
        verificar(l.parteCritica == 2 && perto(l.maxDeslocamento, 1.0 / 3, 1e-3), nome + "max|di| = |d2| ~ 0.333");
        verificar(quadro::situacao(l) == "seguro", nome + "seguro (< 0.4 cm)");
        verificar(l.sistemaPadrao, nome + "reconhecido como sistema do enunciado");
        verificar(l.calibracaoAprovada && l.erroDExato <= quadro::TOL_CALIBRACAO &&
                      l.erroInversaExata <= quadro::TOL_CALIBRACAO,
                  nome + "calibracao APROVADA (d e A^-1 batem com a solucao exata)");
    }
    verificar(j.resultado.iterPorColuna == std::vector<int>({92, 91, 88}), "Jacobi: 92/91/88 iteracoes");
    verificar(s.resultado.iterPorColuna == std::vector<int>({14, 13, 4}), "Seidel: 14/13/4 iteracoes");
    verificar(j.totalIteracoes == 271 && s.totalIteracoes == 31, "total = soma das iteracoes por coluna");
    verificar(!j.criterioLinhas, "criterio das linhas nao satisfeito (|6| > 5 + 1 falha)");
}

// ---------------------------------------------------------------------------
static void testeCasos(const std::vector<quadro::Caso>& casos) {
    std::printf("\n== Demais casos ==\n");

    const quadro::Caso* c01 = acharCaso(casos, "c01_calibracao");
    const quadro::Caso* c02 = acharCaso(casos, "c02_eps_maior");
    if (c01 && c02)
        verificar(quadro::resolver(*c02, gaussJacobi).totalIteracoes <
                      quadro::resolver(*c01, gaussJacobi).totalIteracoes,
                  "eps maior gasta menos iteracoes");

    if (c02) {
        quadro::Linha l = quadro::resolver(*c02, gaussJacobi);
        verificar(l.sistemaPadrao && !l.calibracaoAprovada,
                  "eps = 1e-2 no sistema do enunciado: calibracao REPROVADA (pouca precisao)");
    }

    const quadro::Caso* c03 = acharCaso(casos, "c03_b_dobrado");
    if (c03) {
        quadro::Linha l = quadro::resolver(*c03, gaussSeidel);
        verificar(!l.sistemaPadrao, "b dobrado nao e o sistema do enunciado (sem calibracao)");
        verificar(l.danos && quadro::situacao(l) == "DANOS (d2)", "b dobrado: d2 ~ 0.667 > 0.4 -> DANOS (d2)");
    }

    const quadro::Caso* c04 = acharCaso(casos, "c04_diagonal_dominante");
    if (c04) {
        quadro::Linha l = quadro::resolver(*c04, gaussJacobi);
        verificar(l.criterioLinhas && l.criterioSassenfeld, "diagonal dominante: linhas e Sassenfeld satisfeitos");
    }

    const quadro::Caso* c07 = acharCaso(casos, "c07_jacobi_diverge");
    if (c07) {
        quadro::Linha j = quadro::resolver(*c07, gaussJacobi);
        quadro::Linha s = quadro::resolver(*c07, gaussSeidel);
        verificar(!j.resultado.ok && quadro::situacao(j) == "NAO CONVERGIU", "c07: Jacobi nao converge");
        verificar(s.resultado.ok && !s.danos, "c07: Seidel converge, d = (0.1; 0.2; -0.1)");
        verificar(!j.criterioLinhas && !j.criterioSassenfeld, "c07: nenhum criterio satisfeito");
    }

    const quadro::Caso* c08 = acharCaso(casos, "c08_seidel_diverge");
    if (c08) {
        quadro::Linha j = quadro::resolver(*c08, gaussJacobi);
        quadro::Linha s = quadro::resolver(*c08, gaussSeidel);
        verificar(j.resultado.ok && !j.danos, "c08: Jacobi converge, d = (0.1; 0.2; -0.1)");
        verificar(!s.resultado.ok, "c08: Seidel nao converge");
    }
}

// ---------------------------------------------------------------------------
static void testeQuadroCompleto(const std::vector<quadro::Caso>& casos) {
    quadro::Quadro q = quadro::montar(casos, {gaussJacobi, gaussSeidel});
    std::printf("\n== Quadro completo ==\n");
    verificar(q.metodos.size() == 2, "uma tabela por metodo");
    verificar(q.metodos[0] == "Gauss-Jacobi" && q.metodos[1] == "Gauss-Seidel", "ordem: Jacobi, Seidel");
    verificar(q.linhas[0].size() == casos.size() && q.linhas[1].size() == casos.size(), "uma linha por caso");

    quadro::imprimir(std::cout, q);
    std::cout.flush();

    std::ofstream md("build/quadro_resposta.md");
    if (md) quadro::exportarMarkdown(md, q);
    verificar(static_cast<bool>(md), "gravou build/quadro_resposta.md");
    verificar(quadro::exportarCSV("build/quadro_resposta.csv", q), "gravou build/quadro_resposta.csv");
}

// "make quadro" roda com --quadro: mostra só o quadro resposta, sem as verificações
static int soQuadro() {
    std::vector<quadro::Caso> casos;
    std::string erro;
    if (!quadro::lerListaDeCasos(LISTA, casos, erro)) {
        std::printf("Erro: %s (rode na raiz do projeto)\n", erro.c_str());
        return 1;
    }
    quadro::Quadro q = quadro::montar(casos, {gaussJacobi, gaussSeidel});
    quadro::imprimir(std::cout, q);

    std::ofstream md("build/quadro_resposta.md");
    if (md) quadro::exportarMarkdown(md, q);
    const bool csv = quadro::exportarCSV("build/quadro_resposta.csv", q);
    std::cout << "\nArquivos gerados: " << (md ? "build/quadro_resposta.md  " : "")
              << (csv ? "build/quadro_resposta.csv" : "") << "\n";
    return (md && csv) ? 0 : 1;
}

int main(int argc, char** argv) {
    if (argc > 1 && std::string(argv[1]) == "--quadro") return soQuadro();

    std::vector<quadro::Caso> casos;
    testeLeitura(casos);
    if (casos.empty()) {
        std::printf("\nSem casos para testar (rode na raiz do projeto).\n");
        return 1;
    }
    testeCalibracao(casos);
    testeCasos(casos);
    testeQuadroCompleto(casos);

    std::printf("\n%s (%d falha%s)\n", falhas ? "TESTES FALHARAM" : "TODOS OS TESTES PASSARAM",
                falhas, falhas == 1 ? "" : "s");
    return falhas ? 1 : 0;
}

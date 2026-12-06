// =============================================================================
// main.cpp — Menu principal
//
//   sistema                 menu interativo
//   sistema arquivo.txt     resolve o sistema do arquivo
//   sistema --calibracao    sistema do enunciado
//   sistema --quadro        quadro resposta dos casos de dados/casos/
//
// Rodar na raiz do projeto (os dados são lidos de dados/).
// =============================================================================
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#include "analise/analise.h"
#include "comum/comum.h"
#include "convergencia/convergencia.h"
#include "io/entrada_saida.h"
#include "quadro/quadro_resposta.h"

namespace {

const char* const ARQUIVO_CALIBRACAO = "dados/calibracao.txt";
const char* const LISTA_CASOS = "dados/casos/casos.txt";

// Resolve com Jacobi e Seidel e imprime critérios, resultados, erros e análise.
std::vector<Resultado> resolver(const Entrada& e) {
    io::imprimirEntrada(std::cout, e);
    std::cout << "\n";
    imprimirCriterios(std::cout, e.A);

    std::vector<Resultado> resultados;
    resultados.push_back(gaussJacobi(e));
    resultados.push_back(gaussSeidel(e));

    for (std::size_t m = 0; m < resultados.size(); ++m) {
        const Resultado& r = resultados[m];
        std::cout << "\n";
        io::imprimirResultado(std::cout, r);
        if (!r.ok) continue;
        std::cout << "  erro A*A^-1 = " << io::cientifico(erroMaximoInversa(e.A, r.Ainv))
                  << "   |   residuo A*d - b = " << io::cientifico(residuoMaximo(e.A, r.d, e.b)) << "\n";
        analise::imprimir(std::cout, analise::analisar(e, r));
    }

    if (resultados[0].ok && resultados[1].ok) {
        int jacobi = 0, seidel = 0;
        for (std::size_t j = 0; j < resultados[0].iterPorColuna.size(); ++j) jacobi += resultados[0].iterPorColuna[j];
        for (std::size_t j = 0; j < resultados[1].iterPorColuna.size(); ++j) seidel += resultados[1].iterPorColuna[j];
        std::cout << "\nIteracoes totais: Gauss-Jacobi " << jacobi << " x Gauss-Seidel " << seidel << "\n";
    }
    return resultados;
}

bool resolverArquivo(const std::string& caminho) {
    Entrada e;
    std::string erro;
    if (!io::lerArquivo(caminho, e, erro)) {
        std::cout << "Erro: " << erro << "\n";
        return false;
    }
    resolver(e);
    return true;
}

bool calibrar() {
    Entrada e;
    std::string erro;
    if (!io::lerArquivo(ARQUIVO_CALIBRACAO, e, erro)) {
        std::cout << "Erro: " << erro << " (rode na raiz do projeto)\n";
        return false;
    }
    const std::vector<Resultado> resultados = resolver(e);

    std::cout << "\n";
    for (std::size_t m = 0; m < resultados.size(); ++m) {
        const Calibracao c = checarCalibracao(e, resultados[m], quadro::TOL_CALIBRACAO);
        imprimirCalibracao(std::cout, resultados[m], c, quadro::TOL_CALIBRACAO);
    }
    return true;
}

bool quadroResposta() {
    std::vector<quadro::Caso> casos;
    std::string erro;
    if (!quadro::lerListaDeCasos(LISTA_CASOS, casos, erro)) {
        std::cout << "Erro: " << erro << " (rode na raiz do projeto)\n";
        return false;
    }
    const quadro::Quadro q = quadro::montar(casos, {gaussJacobi, gaussSeidel});
    quadro::imprimir(std::cout, q);

    std::ofstream md("build/quadro_resposta.md");
    if (md) quadro::exportarMarkdown(md, q);
    const bool csv = quadro::exportarCSV("build/quadro_resposta.csv", q);
    std::cout << "\nArquivos gerados: " << (md ? "build/quadro_resposta.md  " : "")
              << (csv ? "build/quadro_resposta.csv" : "") << "\n";
    return true;
}

void menu() {
    for (;;) {
        std::cout << "\n=== Tema 2: A^-1 por Gauss-Jacobi e Gauss-Seidel ===\n"
                  << "  1) Digitar um sistema\n"
                  << "  2) Ler um sistema de arquivo\n"
                  << "  3) Calibracao (sistema do enunciado)\n"
                  << "  4) Quadro resposta (casos de dados/casos)\n"
                  << "  0) Sair\n"
                  << "Opcao: ";
        std::string linha;
        if (!std::getline(std::cin, linha)) return;

        double opcao = -1;
        if (!io::paraNumero(linha, opcao)) opcao = -1;
        std::cout << "\n";

        if (opcao == 0) return;
        if (opcao == 1) {
            Entrada e;
            if (!io::lerTeclado(std::cin, std::cout, e)) return;
            std::cout << "\n";
            resolver(e);
        } else if (opcao == 2) {
            std::cout << "Arquivo (ex.: dados/calibracao.txt): ";
            std::string caminho;
            if (!std::getline(std::cin, caminho)) return;
            caminho.erase(0, caminho.find_first_not_of(" \t\r"));
            caminho.erase(caminho.find_last_not_of(" \t\r") + 1);
            resolverArquivo(caminho);
        } else if (opcao == 3) {
            calibrar();
        } else if (opcao == 4) {
            quadroResposta();
        } else {
            std::cout << "Opcao invalida.\n";
        }
    }
}

}  // namespace

int main(int argc, char** argv) {
    if (argc <= 1) {
        menu();
        return 0;
    }

    const std::string arg = argv[1];
    bool ok;
    if (arg == "--calibracao")
        ok = calibrar();
    else if (arg == "--quadro")
        ok = quadroResposta();
    else
        ok = resolverArquivo(arg);
    return ok ? 0 : 1;
}

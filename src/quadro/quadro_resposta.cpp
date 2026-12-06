// =============================================================================
// quadro_resposta.cpp — Quadro resposta Jacobi x Seidel (David)
// =============================================================================
#include "quadro/quadro_resposta.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <sstream>

#include "convergencia/convergencia.h"

namespace quadro {

// ---------------------------------------------------------------------------
// Leitura dos casos
// ---------------------------------------------------------------------------

static std::string nomeDoArquivo(const std::string& caminho) {
    std::size_t barra = caminho.find_last_of("/\\");
    std::string nome = (barra == std::string::npos) ? caminho : caminho.substr(barra + 1);
    std::size_t ponto = nome.rfind('.');
    return (ponto == std::string::npos) ? nome : nome.substr(0, ponto);
}

static std::string pastaDoArquivo(const std::string& caminho) {
    std::size_t barra = caminho.find_last_of("/\\");
    return (barra == std::string::npos) ? std::string() : caminho.substr(0, barra + 1);
}

bool lerCaso(const std::string& arquivo, Caso& caso, std::string& erro) {
    std::ifstream in(arquivo.c_str());
    if (!in) {
        erro = "nao foi possivel abrir " + arquivo;
        return false;
    }

    Entrada e;
    if (!(in >> e.n) || e.n <= 0) {
        erro = arquivo + ": n invalido";
        return false;
    }
    e.A.assign(e.n, Vetor(e.n, 0.0));
    for (int i = 0; i < e.n; ++i)
        for (int j = 0; j < e.n; ++j)
            if (!(in >> e.A[i][j])) {
                erro = arquivo + ": faltam termos da matriz A";
                return false;
            }
    e.b.assign(e.n, 0.0);
    for (int i = 0; i < e.n; ++i)
        if (!(in >> e.b[i])) {
            erro = arquivo + ": faltam termos do vetor b";
            return false;
        }
    if (!(in >> e.eps) || !(e.eps > 0.0)) {
        erro = arquivo + ": precisao eps invalida";
        return false;
    }

    caso.nome = nomeDoArquivo(arquivo);
    caso.entrada = e;
    return true;
}

bool lerListaDeCasos(const std::string& arquivoLista, std::vector<Caso>& casos,
                     std::string& erro) {
    std::ifstream in(arquivoLista.c_str());
    if (!in) {
        erro = "nao foi possivel abrir " + arquivoLista;
        return false;
    }
    const std::string pasta = pastaDoArquivo(arquivoLista);

    std::string linha;
    while (std::getline(in, linha)) {
        // tira espaços e '\r' (arquivo salvo no Windows)
        linha.erase(0, linha.find_first_not_of(" \t\r"));
        std::size_t fim = linha.find_last_not_of(" \t\r");
        if (fim == std::string::npos) continue;
        linha.erase(fim + 1);
        if (linha[0] == '#') continue;

        const bool absoluto = linha[0] == '/' || linha[0] == '\\' ||
                              (linha.size() > 1 && linha[1] == ':');
        Caso c;
        if (!lerCaso(absoluto ? linha : pasta + linha, c, erro)) return false;
        casos.push_back(c);
    }
    if (casos.empty()) {
        erro = arquivoLista + ": nenhum caso listado";
        return false;
    }
    return true;
}

// ---------------------------------------------------------------------------
// Resolução e verificações
// ---------------------------------------------------------------------------

Linha resolver(const Caso& caso, Metodo metodo) {
    const Entrada& e = caso.entrada;
    Linha l;
    l.caso = caso.nome;
    l.n = e.n;
    l.eps = e.eps;
    l.A = e.A;
    l.b = e.b;

    // critérios de convergência (módulo convergencia/): dependem só de A
    const CriterioLinhas linhas = criterioLinhas(e.A);
    const CriterioSassenfeld sassenfeld = criterioSassenfeld(e.A);
    l.criterioLinhas = linhas.satisfeito;
    l.betaMax = sassenfeld.maximo;
    l.criterioSassenfeld = sassenfeld.satisfeito;

    l.resultado = metodo(e);
    const Resultado& r = l.resultado;
    for (std::size_t j = 0; j < r.iterPorColuna.size(); ++j) l.totalIteracoes += r.iterPorColuna[j];
    if (!r.ok) return l;

    // verificação dos resultados (módulo convergencia/)
    l.erroInversa = erroMaximoInversa(e.A, r.Ainv);
    l.residuo = residuoMaximo(e.A, r.d, e.b);

    // deslocamento crítico
    for (int i = 0; i < e.n; ++i)
        if (std::fabs(r.d[i]) > l.maxDeslocamento) {
            l.maxDeslocamento = std::fabs(r.d[i]);
            l.parteCritica = i + 1;
        }
    l.danos = l.maxDeslocamento > LIMITE_CM;

    // calibração: compara com a solução exata quando o sistema é o do enunciado
    const Calibracao cal = checarCalibracao(e, r, TOL_CALIBRACAO);
    l.sistemaPadrao = cal.ehSistemaPadrao;
    if (cal.ehSistemaPadrao) {
        l.erroDExato = cal.erroDExato;
        l.erroInversaExata = cal.erroInversaExata;
        l.calibracaoAprovada = cal.aprovada;
    }
    return l;
}

Quadro montar(const std::vector<Caso>& casos, const std::vector<Metodo>& metodos) {
    Quadro q;
    for (std::size_t m = 0; m < metodos.size(); ++m) {
        std::vector<Linha> linhas;
        for (std::size_t c = 0; c < casos.size(); ++c) linhas.push_back(resolver(casos[c], metodos[m]));
        q.metodos.push_back(linhas.empty() ? std::string("?") : linhas[0].resultado.metodo);
        q.linhas.push_back(linhas);
    }
    return q;
}

std::string situacao(const Linha& l) {
    if (!l.resultado.ok) return "NAO CONVERGIU";
    std::ostringstream s;
    if (l.danos)
        s << "DANOS (d" << l.parteCritica << ")";
    else
        s << "seguro";
    return s.str();
}

// ---------------------------------------------------------------------------
// Formatação das células
// ---------------------------------------------------------------------------

static std::string num(double v, const char* fmt) {
    char buf[64];
    std::snprintf(buf, sizeof buf, fmt, v);
    return buf;
}

// eps como "1e-4" (mesma saída no Linux e no Windows, que imprime "1e-004" com %e)
static std::string eps(double v) {
    const double expoente = std::floor(std::log10(v));
    const double mantissa = v / std::pow(10.0, expoente);
    if (std::fabs(mantissa - std::floor(mantissa + 0.5)) > 1e-9) return num(v, "%g");
    return num(std::floor(mantissa + 0.5), "%.0f") + "e" + num(expoente, "%.0f");
}

// notação científica curta, ex.: 2.2e-4 (o %e do MinGW imprime "2.2e-004")
static std::string sci(double v) {
    if (v == 0.0) return "0";
    double expoente = std::floor(std::log10(std::fabs(v)));
    double mantissa = v / std::pow(10.0, expoente);
    if (std::fabs(mantissa) >= 9.95) {  // 9.96e-5 arredonda para 1.0e-4
        mantissa /= 10.0;
        expoente += 1.0;
    }
    return num(mantissa, "%.1f") + "e" + num(expoente, "%.0f");
}

static std::string vetor(const Vetor& v) {
    std::string s = "(";
    for (std::size_t i = 0; i < v.size(); ++i) s += (i ? "; " : "") + num(v[i], "%.5f");
    return s + ")";
}

static std::string iteracoes(const std::vector<int>& it) {
    std::string s;
    for (std::size_t i = 0; i < it.size(); ++i) s += (i ? "/" : "") + num(it[i], "%.0f");
    return s;
}

static std::string simNao(bool v) { return v ? "sim" : "nao"; }

// Matriz em uma linha só, ex.: [5 3 1; 5 6 1; 1 6 7]  (Markdown e CSV)
static std::string matrizLinha(const Matriz& M, const char* fmt) {
    std::string s = "[";
    for (std::size_t i = 0; i < M.size(); ++i) {
        s += i ? "; " : "";
        for (std::size_t j = 0; j < M[i].size(); ++j) s += (j ? " " : "") + num(M[i][j], fmt);
    }
    return s + "]";
}

// Vetor em uma linha só, ex.: (1; 2; 3)
static std::string vetorLinha(const Vetor& v, const char* fmt) {
    std::string s = "(";
    for (std::size_t i = 0; i < v.size(); ++i) s += (i ? "; " : "") + num(v[i], fmt);
    return s + ")";
}

// Linha da calibração (só no sistema do enunciado), ex.:
// CALIBRACAO: erro d x exato = 2.6e-5 | erro A^-1 x exata = 1.2e-5 (tol 1e-3) -> APROVADA
static std::string textoCalibracao(const Linha& l) {
    return "CALIBRACAO (sistema do enunciado): erro d x exato = " + sci(l.erroDExato) +
           "   |   erro A^-1 x exata = " + sci(l.erroInversaExata) + "   (tol " +
           eps(TOL_CALIBRACAO) + ")   ->   " + (l.calibracaoAprovada ? "APROVADA" : "REPROVADA");
}

static std::vector<std::string> cabecalhoMetodo() {
    return {"Caso", "n", "eps", "[A]", "{b}", "A^-1", "d (cm)", "iter/coluna", "total",
            "erro A*A^-1", "residuo", "max|di|", "situacao"};
}

static std::vector<std::string> celulasMetodo(const Linha& l) {
    const Resultado& r = l.resultado;
    if (!r.ok)
        return {l.caso, num(l.n, "%.0f"), eps(l.eps), matrizLinha(l.A, "%g"), vetorLinha(l.b, "%g"),
                "-", "-", iteracoes(r.iterPorColuna), num(l.totalIteracoes, "%.0f"), "-", "-", "-",
                situacao(l)};
    return {l.caso,
            num(l.n, "%.0f"),
            eps(l.eps),
            matrizLinha(l.A, "%g"),
            vetorLinha(l.b, "%g"),
            matrizLinha(r.Ainv, "%.4f"),
            vetor(r.d),
            iteracoes(r.iterPorColuna),
            num(l.totalIteracoes, "%.0f"),
            sci(l.erroInversa),
            sci(l.residuo),
            num(l.maxDeslocamento, "%.5f"),
            situacao(l)};
}

// Comparação entre o primeiro e o segundo método (Jacobi x Seidel)
static std::vector<std::string> cabecalhoComparacao(const Quadro& q) {
    return {"Caso", "crit. linhas", "Sassenfeld (beta max)", "iter " + q.metodos[0],
            "iter " + q.metodos[1], "max|d1-d2|", "situacao"};
}

static std::vector<std::string> celulasComparacao(const Linha& a, const Linha& b) {
    std::string diferenca = "-";
    if (a.resultado.ok && b.resultado.ok) {
        double maxDif = 0.0;
        for (std::size_t i = 0; i < a.resultado.d.size(); ++i)
            maxDif = std::max(maxDif, std::fabs(a.resultado.d[i] - b.resultado.d[i]));
        diferenca = sci(maxDif);
    }
    std::string sit = situacao(a) == situacao(b) ? situacao(a) : situacao(a) + " x " + situacao(b);
    return {a.caso,
            simNao(a.criterioLinhas),
            simNao(a.criterioSassenfeld) + " (" + num(a.betaMax, "%.3f") + ")",
            num(a.totalIteracoes, "%.0f"),
            num(b.totalIteracoes, "%.0f"),
            diferenca,
            sit};
}

using Tabela = std::vector<std::vector<std::string>>;

// Tabela com bordas ASCII (+---+), que aparecem certo em qualquer terminal
// (Git Bash, PowerShell, cmd e Linux). A primeira linha é o cabeçalho.
// direita[j]: coluna j alinhada à direita (números); larguraMin[j]: largura
// mínima da coluna, para que tabelas parecidas fiquem com o mesmo tamanho.
static void tabelaCaixa(std::ostream& out, const Tabela& t, const std::string& recuo,
                        const std::vector<bool>& direita, const std::vector<std::size_t>& larguraMin) {
    std::vector<std::size_t> larg(t[0].size(), 0);
    for (std::size_t j = 0; j < larg.size() && j < larguraMin.size(); ++j) larg[j] = larguraMin[j];
    for (std::size_t i = 0; i < t.size(); ++i)
        for (std::size_t j = 0; j < t[i].size(); ++j) larg[j] = std::max(larg[j], t[i][j].size());

    std::string borda = recuo + "+";
    for (std::size_t j = 0; j < larg.size(); ++j) borda += std::string(larg[j] + 2, '-') + "+";

    out << borda << '\n';
    for (std::size_t i = 0; i < t.size(); ++i) {
        out << recuo << '|';
        for (std::size_t j = 0; j < t[i].size(); ++j) {
            const std::string espaco(larg[j] - t[i][j].size(), ' ');
            const bool aDireita = i > 0 && j < direita.size() && direita[j];  // cabeçalho à esquerda
            out << ' ' << (aDireita ? espaco + t[i][j] : t[i][j] + espaco) << " |";
        }
        out << '\n';
        if (i == 0) out << borda << '\n';
    }
    out << borda << '\n';
}

// Valor de d com marcador '*' quando passa do limite de 0,4 cm
static std::string deslocamento(double v) {
    return num(v, "%.5f") + (std::fabs(v) > LIMITE_CM ? " *" : "  ");
}

// Junta números alinhados à direita numa célula, ex.: " 5  3  1"
static std::string linhaAlinhada(const Vetor& v, const char* fmt, std::size_t largura) {
    std::string s;
    for (std::size_t j = 0; j < v.size(); ++j) {
        const std::string x = num(v[j], fmt);
        s += (j ? " " : "") + std::string(largura > x.size() ? largura - x.size() : 0, ' ') + x;
    }
    return s;
}

static std::size_t larguraMaxima(const Matriz& M, const char* fmt) {
    std::size_t larg = 0;
    for (std::size_t i = 0; i < M.size(); ++i)
        for (std::size_t j = 0; j < M[i].size(); ++j) larg = std::max(larg, num(M[i][j], fmt).size());
    return larg;
}

// Bloco de um caso em um método: [A] | {b} | A^-1 | {d}, e as verificações embaixo
static void blocoCaso(std::ostream& out, const Linha& l, std::size_t indice, std::size_t total) {
    const std::string recuo = "  ";
    const Resultado& r = l.resultado;

    out << "\n" << recuo << "Caso " << indice << "/" << total << ": " << l.caso << "   (n = " << l.n
        << ", eps = " << eps(l.eps) << ")\n";
    out << recuo << "Criterio das linhas: " << simNao(l.criterioLinhas)
        << "   |   Sassenfeld: " << simNao(l.criterioSassenfeld)
        << " (beta max = " << num(l.betaMax, "%.3f") << ")\n";

    const std::size_t largA = larguraMaxima(l.A, "%g");
    const std::size_t largInv = r.ok ? larguraMaxima(r.Ainv, "%.5f") : 0;

    Tabela t;
    t.push_back({"[A]", "{b}", "A^-1", "{d} (cm)"});
    for (int i = 0; i < l.n; ++i)
        t.push_back({linhaAlinhada(l.A[i], "%g", largA), num(l.b[i], "%g"),
                     r.ok ? linhaAlinhada(r.Ainv[i], "%.5f", largInv) : "-",
                     r.ok ? deslocamento(r.d[i]) : "-  "});
    tabelaCaixa(out, t, recuo, {false, true, false, true}, {0, 0, 0, 10});

    out << recuo << "iteracoes por coluna: " << iteracoes(r.iterPorColuna) << "   (total "
        << l.totalIteracoes << ")\n";
    if (!r.ok) {
        out << recuo << "situacao: NAO CONVERGIU  (" << r.erro << ")\n";
        return;
    }
    out << recuo << "erro A*A^-1 = " << sci(l.erroInversa) << "   |   residuo A*d - b = "
        << sci(l.residuo) << "\n";
    out << recuo << "max |di| = " << num(l.maxDeslocamento, "%.5f") << " cm (d" << l.parteCritica
        << ")   ->   situacao: " << situacao(l) << "\n";
    if (l.sistemaPadrao) out << recuo << textoCalibracao(l) << "\n";
}

// Resumo final: uma linha por caso, uma coluna por método
static void resumo(std::ostream& out, const Quadro& q) {
    const std::string recuo = "  ";
    out << "\n";

    Tabela t;
    std::vector<std::string> cab = {"Caso", "n", "Linhas", "Sassenfeld"};
    std::vector<bool> direita = {false, true, false, false};
    for (std::size_t m = 0; m < q.metodos.size(); ++m) {
        cab.push_back(q.metodos[m]);
        cab.push_back("it");
        direita.push_back(false);
        direita.push_back(true);
    }
    t.push_back(cab);

    for (std::size_t c = 0; c < q.linhas[0].size(); ++c) {
        const Linha& base = q.linhas[0][c];
        std::vector<std::string> linha = {base.caso, num(base.n, "%.0f"), simNao(base.criterioLinhas),
                                          simNao(base.criterioSassenfeld) + " (" +
                                              num(base.betaMax, "%.3f") + ")"};
        for (std::size_t m = 0; m < q.metodos.size(); ++m) {
            const Linha& l = q.linhas[m][c];
            linha.push_back(situacao(l));
            linha.push_back(num(l.totalIteracoes, "%.0f"));
        }
        t.push_back(linha);
    }
    tabelaCaixa(out, t, recuo, direita, std::vector<std::size_t>());
}

static void tabelaMarkdown(std::ostream& out, const Tabela& t) {
    for (std::size_t i = 0; i < t.size(); ++i) {
        out << '|';
        for (std::size_t j = 0; j < t[i].size(); ++j) {
            std::string celula;  // '|' dentro da célula ("max|di|") quebraria a tabela
            for (std::size_t k = 0; k < t[i][j].size(); ++k)
                celula += (t[i][j][k] == '|') ? std::string("\\|") : std::string(1, t[i][j][k]);
            out << ' ' << celula << " |";
        }
        out << '\n';
        if (i == 0) {
            out << '|';
            for (std::size_t j = 0; j < t[i].size(); ++j) out << "---|";
            out << '\n';
        }
    }
}

static Tabela tabelaMetodo(const std::vector<Linha>& linhas) {
    Tabela t(1, cabecalhoMetodo());
    for (std::size_t c = 0; c < linhas.size(); ++c) t.push_back(celulasMetodo(linhas[c]));
    return t;
}

static Tabela tabelaComparacao(const Quadro& q) {
    Tabela t(1, cabecalhoComparacao(q));
    for (std::size_t c = 0; c < q.linhas[0].size(); ++c)
        t.push_back(celulasComparacao(q.linhas[0][c], q.linhas[1][c]));
    return t;
}

// ---------------------------------------------------------------------------
// Saídas
// ---------------------------------------------------------------------------

static std::string maiusculas(std::string s) {
    for (std::size_t i = 0; i < s.size(); ++i)
        if (s[i] >= 'a' && s[i] <= 'z') s[i] = static_cast<char>(s[i] - 'a' + 'A');
    return s;
}

void imprimir(std::ostream& out, const Quadro& q) {
    if (q.linhas.empty() || q.linhas[0].empty()) return;
    const std::size_t nCasos = q.linhas[0].size();

    // monta o texto de cada parte antes, para as linhas '=' terem a largura da maior tabela
    std::vector<std::string> partes;
    for (std::size_t m = 0; m < q.metodos.size(); ++m) {
        std::ostringstream s;
        for (std::size_t c = 0; c < nCasos; ++c) blocoCaso(s, q.linhas[m][c], c + 1, nCasos);
        partes.push_back(s.str());
    }
    std::ostringstream tabelaResumo;
    resumo(tabelaResumo, q);

    std::size_t largura = 60;
    for (std::size_t p = 0; p <= partes.size(); ++p) {
        std::istringstream linhas(p < partes.size() ? partes[p] : tabelaResumo.str());
        for (std::string s; std::getline(linhas, s);) largura = std::max(largura, s.size());
    }
    const std::string linhaDupla(largura, '='), linhaSimples(largura, '-');

    for (std::size_t m = 0; m < q.metodos.size(); ++m) {
        out << "\n" << linhaDupla << "\n";
        out << "  QUADRO RESPOSTA - " << maiusculas(q.metodos[m]) << "\n";
        out << "  d = A^-1 * b  |  danos quando |di| > " << num(LIMITE_CM, "%.1f") << " cm  |  "
            << nCasos << " casos variando [A], {b} e eps\n";
        out << linhaDupla << "\n";
        out << partes[m];
    }

    out << "\n" << linhaDupla << "\n";
    out << "  RESUMO COMPARATIVO\n";
    out << linhaDupla << "\n";
    out << tabelaResumo.str();

    out << "\n  Legenda:  * = |di| acima de " << num(LIMITE_CM, "%.1f") << " cm"
        << "   |   it = total de iteracoes nas n colunas de A^-1\n"
        << "            erro A*A^-1 = max|A*A^-1 - I|   |   residuo = max|A*d - b|\n";
    out << linhaSimples << "\n";
}

void exportarMarkdown(std::ostream& out, const Quadro& q) {
    for (std::size_t m = 0; m < q.metodos.size(); ++m) {
        out << "\n### Quadro resposta: " << q.metodos[m] << "\n\n";
        tabelaMarkdown(out, tabelaMetodo(q.linhas[m]));
        for (std::size_t c = 0; c < q.linhas[m].size(); ++c)
            if (q.linhas[m][c].sistemaPadrao)
                out << "\n" << q.linhas[m][c].caso << " -- " << textoCalibracao(q.linhas[m][c]) << "\n";
    }
    if (q.metodos.size() >= 2) {
        out << "\n### Comparação: " << q.metodos[0] << " x " << q.metodos[1] << "\n\n";
        tabelaMarkdown(out, tabelaComparacao(q));
    }
}

bool exportarCSV(const std::string& arquivo, const Quadro& q) {
    std::ofstream out(arquivo.c_str());
    if (!out) return false;

    out << "metodo;caso;n;eps;iter_por_coluna;total_iter;erro_inversa;residuo;max_di;"
           "parte_critica;situacao;criterio_linhas;beta_max;A;b;A_inversa";
    std::size_t nMax = 0;
    for (std::size_t m = 0; m < q.linhas.size(); ++m)
        for (std::size_t c = 0; c < q.linhas[m].size(); ++c)
            nMax = std::max(nMax, static_cast<std::size_t>(q.linhas[m][c].n));
    for (std::size_t i = 1; i <= nMax; ++i) out << ";d" << i;
    out << '\n';

    for (std::size_t m = 0; m < q.linhas.size(); ++m)
        for (std::size_t c = 0; c < q.linhas[m].size(); ++c) {
            const Linha& l = q.linhas[m][c];
            std::vector<std::string> campos = {q.metodos[m],
                                               l.caso,
                                               num(l.n, "%.0f"),
                                               num(l.eps, "%g"),
                                               iteracoes(l.resultado.iterPorColuna),
                                               num(l.totalIteracoes, "%.0f"),
                                               num(l.erroInversa, "%.6g"),
                                               num(l.residuo, "%.6g"),
                                               num(l.maxDeslocamento, "%.6f"),
                                               num(l.parteCritica, "%.0f"),
                                               situacao(l),
                                               simNao(l.criterioLinhas),
                                               num(l.betaMax, "%.6f"),
                                               // entre aspas: as matrizes têm ';' por dentro
                                               "\"" + matrizLinha(l.A, "%g") + "\"",
                                               "\"" + vetorLinha(l.b, "%g") + "\"",
                                               l.resultado.ok
                                                   ? "\"" + matrizLinha(l.resultado.Ainv, "%.6f") + "\""
                                                   : std::string("-")};
            for (std::size_t i = 0; i < nMax; ++i)
                campos.push_back(i < l.resultado.d.size() ? num(l.resultado.d[i], "%.6f") : "");

            for (std::size_t k = 0; k < campos.size(); ++k) {
                std::string s = campos[k];
                if (k != 4)  // vírgula decimal (exceto a coluna "a/b/c" de iterações)
                    std::replace(s.begin(), s.end(), '.', ',');
                out << (k ? ";" : "") << s;
            }
            out << '\n';
        }
    return true;
}

}  // namespace quadro

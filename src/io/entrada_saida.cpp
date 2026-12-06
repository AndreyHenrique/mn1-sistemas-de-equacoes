// =============================================================================
// entrada_saida.cpp
// =============================================================================
#include "io/entrada_saida.h"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>

namespace io {

namespace {

const double LIMITE_CM = 0.4;  // marca '*' em |di| acima disso

std::string num(double v, const char* fmt) {
    char buf[64];
    std::snprintf(buf, sizeof buf, fmt, v);
    return buf;
}

std::string iteracoes(const std::vector<int>& it) {
    int total = 0;
    std::string s;
    for (std::size_t i = 0; i < it.size(); ++i) {
        s += (i ? "/" : "") + std::to_string(it[i]);
        total += it[i];
    }
    return s + "   (total " + std::to_string(total) + ")";
}

// Pede uma linha com 'quantidade' números até vir uma válida.
bool lerLinha(std::istream& in, std::ostream& out, const std::string& pedido, std::size_t quantidade,
              Vetor& valores) {
    std::string linha;
    for (;;) {
        out << pedido;
        out.flush();
        if (!std::getline(in, linha)) return false;

        std::istringstream tokens(linha);
        std::string t;
        Vetor lidos;
        bool ok = true;
        double v = 0.0;
        while (tokens >> t) {
            if (!paraNumero(t, v)) { ok = false; break; }
            lidos.push_back(v);
        }
        if (ok && lidos.size() == quantidade) {
            valores = lidos;
            return true;
        }
        out << "  Entrada invalida: digite " << quantidade << " numero" << (quantidade == 1 ? "" : "s")
            << " separado" << (quantidade == 1 ? "" : "s") << " por espaco.\n";
    }
}

}  // namespace

bool paraNumero(const std::string& texto, double& valor) {
    if (texto.empty()) return false;
    std::string t = texto;
    for (std::size_t i = 0; i < t.size(); ++i)
        if (t[i] == ',') t[i] = '.';
    char* fim = nullptr;
    const double v = std::strtod(t.c_str(), &fim);
    if (fim == t.c_str() || *fim != '\0' || !std::isfinite(v)) return false;
    valor = v;
    return true;
}

bool validar(const Entrada& e, std::string& erro) {
    if (e.n <= 0) {
        erro = "n deve ser maior que zero";
        return false;
    }
    const std::size_t n = static_cast<std::size_t>(e.n);
    if (e.A.size() != n) {
        erro = "a matriz A deve ter n linhas";
        return false;
    }
    for (std::size_t i = 0; i < n; ++i) {
        if (e.A[i].size() != n) {
            erro = "a linha " + std::to_string(i + 1) + " de A deve ter n termos";
            return false;
        }
        for (std::size_t j = 0; j < n; ++j)
            if (!std::isfinite(e.A[i][j])) {
                erro = "A tem um valor que nao e numero";
                return false;
            }
    }
    if (e.b.size() != n) {
        erro = "o vetor b deve ter n termos";
        return false;
    }
    for (std::size_t i = 0; i < n; ++i)
        if (!std::isfinite(e.b[i])) {
            erro = "b tem um valor que nao e numero";
            return false;
        }
    if (!std::isfinite(e.eps) || !(e.eps > 0.0)) {
        erro = "a precisao eps deve ser maior que zero";
        return false;
    }
    return true;
}

bool lerArquivo(const std::string& caminho, Entrada& e, std::string& erro) {
    std::ifstream in(caminho.c_str());
    if (!in) {
        erro = "nao foi possivel abrir " + caminho;
        return false;
    }

    // n, A, b e eps, nessa ordem
    Vetor termos;
    std::string t;
    while (in >> t) {
        double v = 0.0;
        if (!paraNumero(t, v)) {
            erro = caminho + ": \"" + t + "\" nao e um numero";
            return false;
        }
        termos.push_back(v);
    }

    if (termos.empty() || termos[0] != std::floor(termos[0]) || termos[0] <= 0 || termos[0] > 1000) {
        erro = caminho + ": n invalido (primeira linha)";
        return false;
    }
    const std::size_t n = static_cast<std::size_t>(termos[0]);
    const std::size_t esperado = 1 + n * n + n + 1;
    if (termos.size() != esperado) {
        erro = caminho + ": esperados " + std::to_string(esperado) + " numeros (n, A, b, eps) para n = " +
               std::to_string(n) + ", mas ha " + std::to_string(termos.size());
        return false;
    }

    Entrada lida;
    lida.n = static_cast<int>(n);
    std::size_t k = 1;
    lida.A.assign(n, Vetor(n, 0.0));
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) lida.A[i][j] = termos[k++];
    lida.b.assign(n, 0.0);
    for (std::size_t i = 0; i < n; ++i) lida.b[i] = termos[k++];
    lida.eps = termos[k];

    if (!validar(lida, erro)) {
        erro = caminho + ": " + erro;
        return false;
    }
    e = lida;
    return true;
}

bool lerTeclado(std::istream& in, std::ostream& out, Entrada& e) {
    Entrada lida;
    Vetor v;

    for (;;) {
        if (!lerLinha(in, out, "n (numero de deslocamentos): ", 1, v)) return false;
        if (v[0] == std::floor(v[0]) && v[0] >= 1 && v[0] <= 1000) break;
        out << "  n deve ser um inteiro maior que zero.\n";
    }
    lida.n = static_cast<int>(v[0]);
    const std::size_t n = static_cast<std::size_t>(lida.n);

    out << "Matriz [A] (" << n << " linhas de " << n << " numeros):\n";
    lida.A.assign(n, Vetor(n, 0.0));
    for (std::size_t i = 0; i < n; ++i)
        if (!lerLinha(in, out, "  linha " + std::to_string(i + 1) + ": ", n, lida.A[i])) return false;

    lida.b.assign(n, 0.0);
    if (!lerLinha(in, out, "Vetor {b} (" + std::to_string(n) + " numeros): ", n, lida.b)) return false;

    for (;;) {
        if (!lerLinha(in, out, "Precisao eps (ex.: 1e-4): ", 1, v)) return false;
        if (v[0] > 0.0) break;
        out << "  eps deve ser maior que zero.\n";
    }
    lida.eps = v[0];

    e = lida;
    return true;
}

std::string cientifico(double valor) {
    if (valor == 0.0) return "0";
    double expoente = std::floor(std::log10(std::fabs(valor)));
    double mantissa = valor / std::pow(10.0, expoente);
    if (std::fabs(mantissa) >= 9.95) {  // 9.96e-5 arredonda para 1.0e-4
        mantissa /= 10.0;
        expoente += 1.0;
    }
    return num(mantissa, "%.1f") + "e" + num(expoente, "%.0f");
}

void imprimirMatriz(std::ostream& out, const Matriz& M, int casas, const std::string& recuo) {
    const std::string fmt = "%" + std::to_string(casas + 4) + "." + std::to_string(casas) + "f";
    for (std::size_t i = 0; i < M.size(); ++i) {
        out << recuo;
        for (std::size_t j = 0; j < M[i].size(); ++j) out << (j ? " " : "") << num(M[i][j], fmt.c_str());
        out << "\n";
    }
}

void imprimirEntrada(std::ostream& out, const Entrada& e) {
    out << "Sistema lido: n = " << e.n << ", eps = " << num(e.eps, "%g") << "\n";
    out << "[A] | {b}\n";
    for (std::size_t i = 0; i < e.A.size(); ++i) {
        out << "  ";
        for (std::size_t j = 0; j < e.A[i].size(); ++j) out << (j ? " " : "") << num(e.A[i][j], "%8g");
        out << "  | " << num(e.b[i], "%g") << "\n";
    }
}

void imprimirResultado(std::ostream& out, const Resultado& r) {
    out << "[" << r.metodo << "]\n";
    if (!r.ok) {
        out << "  NAO CONVERGIU: " << r.erro << "\n";
        if (!r.iterPorColuna.empty()) out << "  iteracoes por coluna: " << iteracoes(r.iterPorColuna) << "\n";
        return;
    }
    out << "  A^-1:\n";
    imprimirMatriz(out, r.Ainv, 5, "    ");
    out << "  {d} (cm):\n";
    for (std::size_t i = 0; i < r.d.size(); ++i)
        out << "    d" << i + 1 << " = " << num(r.d[i], "%8.5f") << (std::fabs(r.d[i]) > LIMITE_CM ? "  *" : "") << "\n";
    out << "  iteracoes por coluna: " << iteracoes(r.iterPorColuna) << "\n";
}

}  // namespace io

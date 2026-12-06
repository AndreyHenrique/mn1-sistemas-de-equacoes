# src/quadro — Quadro resposta (David)

Arquivos: `quadro_resposta.h` / `quadro_resposta.cpp` e `testes/teste_quadro.cpp`.

Atende o item d) do enunciado: um quadro resposta para cada método, variando [A] e {b}.
Os casos são os arquivos listados em `dados/casos/casos.txt` (ver `dados/casos/README.md`).

## Saída no terminal (`quadro::imprimir`)

1. **Quadro do Gauss-Jacobi.** Um bloco por caso:
   - n, ε, critério das linhas e de Sassenfeld (com o β máximo);
   - tabela com [A], {b}, A⁻¹ calculada e {d} (cm), com `*` em todo |dᵢ| > 0,4 cm;
   - iterações por coluna de A⁻¹ e o total;
   - erro de A·A⁻¹ (`erroMaximoInversa`) e resíduo de A·d − b (`residuoMaximo`);
   - max |dᵢ| e a situação: `seguro`, `DANOS (dᵢ)` ou `NAO CONVERGIU`.
2. **Quadro do Gauss-Seidel**, no mesmo formato.
3. **Resumo comparativo.** Uma linha por caso, com os critérios e, para cada método, a situação e o total de iterações.

## Markdown e CSV

- `exportarMarkdown`: uma tabela por método, com [A], {b}, A⁻¹, d, iterações, erro, resíduo e situação, e depois a comparação.
- `exportarCSV`: separador `;` e vírgula decimal, para abrir no Excel. As matrizes vão entre aspas.

## Uso (no `main.cpp`)

```cpp
#include "quadro/quadro_resposta.h"

std::vector<quadro::Caso> casos;
std::string erro;
if (quadro::lerListaDeCasos("dados/casos/casos.txt", casos, erro)) {
    quadro::Quadro q = quadro::montar(casos, {gaussJacobi, gaussSeidel});
    quadro::imprimir(std::cout, q);                    // terminal / demo
    std::ofstream md("quadro_resposta.md");
    quadro::exportarMarkdown(md, q);                   // slides
    quadro::exportarCSV("quadro_resposta.csv", q);     // Excel
}
```

O quadro gerado está em [docs/quadro_resposta.md](../../docs/quadro_resposta.md).

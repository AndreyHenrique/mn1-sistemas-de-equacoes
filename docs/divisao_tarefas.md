# Divisão de tarefas — Tema 2

## Quem faz o quê

| Pessoa | Código (pasta) | Apresenta | Tempo |
|---|---|---|---|
| **Vini** (líder) | `src/comum/comum.h`, `Makefile`, `src/analise/`, integração, `.zip` final | Introdução | 2 min |
| **Andrey** | `src/metodos/metodos_iterativos.*`, `src/metodos/gauss_jacobi.*` | Metodologia: Gauss-Jacobi e A⁻¹ por colunas | 2,5 min |
| **Guilherme** | `src/metodos/gauss_seidel.*`, `apresentacao/template/` | Metodologia: Gauss-Seidel × Jacobi | 2 min |
| **Cauã** | `src/convergencia/` | Exemplos: convergência e calibração | 2,5 min |
| **David** | `src/quadro/`, `dados/casos/` | Exemplos: quadro resposta | 2,5 min |
| **Ismael** | `src/io/`, `src/comum/algebra.cpp`, `src/main.cpp` | Demo ao vivo e conclusão | 3 min |

**Ordem da apresentação:** Vini → Andrey → Guilherme → Cauã → David → Ismael (cerca de 14,5 min, mais 5 min de perguntas).

## Ordem de trabalho

1. **Vini** fecha o `comum.h`. **Guilherme** faz o template de slides.
2. Todos programam em paralelo, nesta prioridade:
   - **Andrey** (Jacobi + infraestrutura) **✔ pronto**;
   - **Guilherme** (Seidel, que só precisa escrever `seidel::passo` e chamar `iterativo::calcularInversaESolucao`);
   - **Ismael** (E/S, `multiplica`, `main`);
   - **Cauã**, **David** e **Vini** (convergência, quadro e análise).
3. Cada um roda `make testes` e entrega a sua parte ao **Vini**.
4. **Vini** integra e gera o executável estático no Linux.
5. **Cauã** confere a calibração e **David** fecha o quadro com o executável integrado.
6. Cada um faz os próprios slides em `apresentacao/partes/`. **Ismael** fecha a conclusão por último, porque depende dos números de Cauã e David.
7. **Ismael** ensaia a demo e **Vini** monta `apresentacao/final/`.
8. A equipe faz um ensaio cronometrado. **Vini** roda `make entrega` e envia o arquivo.

## Quem espera quem

- Todos dependem do `comum.h` (Vini).
- Guilherme segue o padrão do Andrey.
- Cauã e David precisam dos dois métodos para os números finais.
- Vini precisa de todas as partes para integrar.
- Ismael precisa do executável integrado e dos números de Cauã e David.

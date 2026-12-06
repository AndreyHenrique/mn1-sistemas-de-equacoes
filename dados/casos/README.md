# dados/casos — Casos do quadro resposta (David)

`casos.txt` lista os arquivos que o quadro roda, na ordem. Cada arquivo segue o formato de `dados/README.md`.

| Arquivo | n | O que varia | Por que está no quadro |
|---|---|---|---|
| `c01_calibracao.txt` | 3 | nada, é a matriz padrão do enunciado (ε = 10⁻⁴) | calibração: d = (−1/34; 1/3; 5/34) |
| `c02_eps_maior.txt` | 3 | ε = 10⁻² | um ε maior gasta menos iterações e perde precisão |
| `c03_b_dobrado.txt` | 3 | b = (2; 4; 6) | d dobra (d₂ ≈ 0,667 cm) e aparece o alerta de 0,4 cm |
| `c04_diagonal_dominante.txt` | 3 | A diagonal estritamente dominante | converge rápido nos dois métodos |
| `c05_n4.txt` | 4 | n = 4, A tridiagonal | d₃ ≈ 0,431 cm, logo acima do limite |
| `c06_n5.txt` | 5 | n = 5, A tridiagonal | vários dᵢ acima de 0,4 cm |
| `c07_jacobi_diverge.txt` | 3 | A sem dominância diagonal | Jacobi diverge (ρ ≈ 1,118) e Seidel converge (ρ = 0,5) |
| `c08_seidel_diverge.txt` | 3 | A sem dominância diagonal | Jacobi converge (ρ = 0) e Seidel diverge (ρ = 2) |

Nos casos c07 e c08, ρ é o raio espectral da matriz de iteração de cada método. Nesses dois casos, nem o critério das linhas nem o de Sassenfeld são satisfeitos. Mesmo assim, um dos métodos converge, porque os critérios são só suficientes. Os dois casos mostram também que nenhum dos métodos é sempre melhor.

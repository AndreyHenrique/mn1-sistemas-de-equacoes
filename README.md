# Trabalho 2 — Métodos Numéricos I (Tema 2)

Cálculo de deslocamentos `d = A⁻¹·b`, com a inversa `A⁻¹` obtida coluna por coluna
(`A·colⱼ = eⱼ`) pelos métodos de **Gauss-Jacobi** e **Gauss-Seidel**.
Se algum `|dᵢ| > 0,4 cm`, o movimento pode causar danos.

Equipe: Vini (líder), Andrey, Guilherme, Cauã, David, Ismael.
Divisão de tarefas, ordem de trabalho e ordem da apresentação: [docs/divisao_tarefas.md](docs/divisao_tarefas.md).

## Estrutura

```
Trabalho 2/
├── Makefile                  build estático, testes e pacote de entrega        (Vini)
├── README.md
├── src/
│   ├── main.cpp              menu principal                                    (Ismael)
│   ├── comum/
│   │   ├── comum.h           CONTRATO: tipos Entrada/Resultado e assinaturas   (Vini)
│   │   └── algebra.cpp       multiplica() matriz×vetor e matriz×matriz          (Ismael)
│   ├── io/                   leitura (teclado/arquivo), validação, impressão  (Ismael)
│   ├── metodos/
│   │   ├── metodos_iterativos.*  infraestrutura comum Jacobi/Seidel            (Andrey)
│   │   ├── gauss_jacobi.*        Gauss-Jacobi                                  (Andrey)
│   │   └── gauss_seidel.*        Gauss-Seidel                                  (Guilherme)
│   ├── convergencia/         critério das linhas, Sassenfeld, A·A⁻¹≈I, resíduo (Cauã)
│   ├── quadro/               quadro resposta Jacobi × Seidel                   (David)
│   └── analise/              diagnóstico |dᵢ| > 0,4 cm                         (Vini)
├── testes/                   um teste_<modulo>.cpp por módulo                  (cada um o seu)
├── dados/                    arquivos de entrada (.txt)
│   ├── calibracao.txt        matriz padrão do enunciado
│   └── casos/                casos variados para o quadro resposta             (David)
├── apresentacao/
│   ├── template/             modelo único de slides                            (Guilherme)
│   ├── partes/               slides de cada um                                 (cada um o seu)
│   └── final/                apresentação montada                              (Vini)
├── docs/
│   ├── enunciado/            PDF do trabalho
│   └── divisao_tarefas.md
├── build/                    gerado pelo make (não versionar)
└── entrega/                  .zip final gerado por "make entrega" (não versionar)
```

## Como compilar

No Windows (MinGW) troque `make` por `mingw32-make`.

```
make                 # executável final em build/sistema (estático)
make testes          # roda todos os testes de testes/
make teste-jacobi    # roda só um teste (teste-seidel, teste-convergencia, ...)
make entrega         # gera entrega/trabalho2.zip  (Linux, precisa do zip)
make clean
```

## Como executar

Na raiz do projeto (os dados são lidos de `dados/`):

```
./build/sistema                                 menu interativo
./build/sistema dados/casos/c03_b_dobrado.txt   resolve o sistema de um arquivo
./build/sistema --calibracao                    sistema do enunciado
./build/sistema --quadro                        quadro resposta (grava build/quadro_resposta.md e .csv)
```

O caminho do arquivo precisa existir (o de cima é só um exemplo); o formato está em `dados/README.md`.

## Regras do código

1. **Não altere `src/comum/comum.h` sem combinar com o Vini.** Ele é o contrato entre os módulos.
2. Includes sempre a partir de `src/`: `#include "comum/comum.h"`, `#include "metodos/gauss_jacobi.h"`.
3. Cada módulo tem um `.h` (o que os outros podem usar) e um `.cpp` (implementação),
   e funções internas ficam num `namespace` próprio (`jacobi::`, `seidel::`, `convergencia::`, ...).
4. Só a biblioteca padrão do C++11, nada de bibliotecas externas (o executável precisa ser estático).
5. Cada pessoa cria `testes/teste_<modulo>.cpp`, com um `main` que devolve 0 se tudo passar.
   O Makefile acha o teste sozinho.
6. Antes de entregar a sua parte ao Vini, rode `make testes` e confira que tudo passa.

## Calibração esperada (ε = 10⁻⁴)

| | Gauss-Jacobi | Gauss-Seidel |
|---|---|---|
| d | (−0,02941; 0,33333; 0,14706) | (−0,02941; 0,33333; 0,14706) |
| iterações por coluna | 92 / 91 / 88 | 14 / 13 / 4 |
| max \|dᵢ\| | 0,333 cm < 0,4 cm → sem danos | idem |

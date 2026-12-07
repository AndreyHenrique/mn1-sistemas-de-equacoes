# Trabalho 2 — Métodos Numéricos I (Tema 2)

Cálculo de deslocamentos `d = A⁻¹·b`, com a inversa `A⁻¹` obtida coluna por coluna
(`A·colⱼ = eⱼ`) pelos métodos de **Gauss-Jacobi** e **Gauss-Seidel**.
Se algum `|dᵢ| > 0,4 cm`, o movimento pode causar danos.

Equipe: 
* Andrey Henrique de Abreu Carneiro
* Cauã Nobre Fagundes Moura 
* Francisco David Vaz de Sousa 
* Guilherme Monteiro Bessa
* Ismael Gomes da Silva Lira
* Vinicius Oliveira Barbosa

## Estrutura

```
Trabalho 2/
├── Makefile                  build estático, testes e pacote de entrega        
├── README.md
├── src/
│   ├── main.cpp              menu principal                                    
│   ├── comum/
│   │   ├── comum.h           CONTRATO: tipos Entrada/Resultado e assinaturas   
│   │   └── algebra.cpp       multiplica() matriz×vetor e matriz×matriz        
│   ├── io/                   leitura (teclado/arquivo), validação, impressão  
│   ├── metodos/
│   │   ├── metodos_iterativos.*  infraestrutura comum Jacobi/Seidel            
│   │   ├── gauss_jacobi.*        Gauss-Jacobi                                  
│   │   └── gauss_seidel.*        Gauss-Seidel                                  
│   ├── convergencia/         critério das linhas, Sassenfeld, A·A⁻¹≈I, resíduo 
│   ├── quadro/               quadro resposta Jacobi × Seidel                   
│   └── analise/              diagnóstico |dᵢ| > 0,4 cm                         
├── testes/                   um teste_<modulo>.cpp por módulo                  
├── dados/                    arquivos de entrada
│   ├── calibracao.txt        matriz padrão do enunciado
│   └── casos/                casos variados para o quadro resposta             
├── apresentacao/
│   ├── template/             modelo único de slides                            
│   ├── partes/               slides de cada um                                 
│   └── final/                apresentação montada                              
├── docs/
│   ├── enunciado/            PDF do trabalho
│   └── divisao_tarefas.md
├── build/                    gerado pelo make
└── entrega/                  .zip final gerado por "make entrega"
```

## Como compilar

No Linux ou no WSL. Se faltar o compilador: `sudo apt install build-essential zip unzip`.

```
make                 # executável final em build/sistema (estático)
make testes          # roda todos os testes de testes/
make teste-jacobi    # roda só um teste (teste-seidel, teste-quadro, ...)
make entrega         # gera entrega/trabalho2.zip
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

### Pacote de entrega

O `entrega/trabalho2.zip` já traz o executável compilado para Linux x86_64:

```
unzip trabalho2.zip
cd trabalho2
chmod +x sistema
./sistema
```

# =============================================================================
# Makefile — Trabalho 2 de Métodos Numéricos I (Tema 2)
# Responsável: Vini (líder)
#
#   make                -> compila o executável final (estático) em build/sistema
#   make testes         -> compila e roda TODOS os testes de testes/teste_*.cpp
#   make teste-jacobi   -> compila e roda só testes/teste_jacobi.cpp (vale p/ qualquer teste_X)
#   make quadro         -> mostra só o quadro resposta Jacobi x Seidel (dados/casos/)
#   make entrega        -> gera entrega/trabalho2.zip (apresentação + fontes + executável)
#   make clean          -> apaga build/
#
# No Windows (MinGW) use "mingw32-make" no lugar de "make".
# =============================================================================

CXX      ?= g++
CXXFLAGS := -std=c++11 -Wall -Wextra -O2 -Isrc
LDSTATIC := -static

BUILD := build
EXE   := $(BUILD)/sistema

# Todo .cpp dentro de src/ e das subpastas entra no programa
SRCS     := $(wildcard src/*.cpp src/*/*.cpp)
LIB_SRCS := $(filter-out src/main.cpp,$(SRCS))

# Enquanto o Ismael não criar src/comum/algebra.cpp (multiplica), os testes
# usam a versão temporária de testes/stub_multiplica.cpp
ifeq ($(wildcard src/comum/algebra.cpp),)
STUB := testes/stub_multiplica.cpp
endif

TESTES := $(patsubst testes/%.cpp,$(BUILD)/%,$(wildcard testes/teste_*.cpp))

.PHONY: all testes clean entrega quadro

all: $(EXE)

$(EXE): $(SRCS) | $(BUILD)
	$(CXX) $(CXXFLAGS) $(LDSTATIC) -o $@ $(SRCS)

$(BUILD)/teste_%: testes/teste_%.cpp $(LIB_SRCS) $(STUB) | $(BUILD)
	$(CXX) $(CXXFLAGS) -o $@ $< $(LIB_SRCS) $(STUB)

testes: $(TESTES)
	@for t in $(TESTES); do echo "===== $$t"; ./$$t || exit 1; done

teste-%: $(BUILD)/teste_%
	./$<

# Quadro resposta (David): roda os casos de dados/casos/ com Jacobi e Seidel e
# mostra só o quadro (sem as verificações). Também grava build/quadro_resposta.md e .csv.
# -Isrc/comum: contorno enquanto src/convergencia/convergencia.h usar #include "comum.h"
# (o padrão é "comum/comum.h"); pode ser removido depois que isso for corrigido.
quadro: CXXFLAGS += -Isrc/comum
quadro: $(BUILD)/teste_quadro
	./$< --quadro

$(BUILD):
	mkdir -p $(BUILD)

entrega: $(EXE)
	mkdir -p entrega
	rm -f entrega/trabalho2.zip
	zip -r entrega/trabalho2.zip apresentacao/final src $(EXE) Makefile README.md dados

clean:
	rm -rf $(BUILD)

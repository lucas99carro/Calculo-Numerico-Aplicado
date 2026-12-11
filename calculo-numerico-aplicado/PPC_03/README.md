# PPC 03 - Condução transiente 1D em parede plana com geração interna

## O que o programa faz

Resolve a equação do calor em uma parede com simetria no centro (x = 0) e convecção na superfície (x = L):

`∂T/∂t = α ∂²T/∂x² + q/(ρ cp)`

Usa diferenças finitas com esquema implícito, e o sistema tridiagonal de cada passo é resolvido pelo algoritmo de Thomas. São três partes: validação sem geração, limite quando q → 0 e um caso com valores de combustível nuclear (UO2).

Obs.: no enunciado o termo fonte aparece como `q/(ρ cp)`, mas para bater as unidades ele precisa ser multiplicado por `Δt`.

## Variáveis

| Variável | Significado | Unidade | Tipo |
|---|---|---|---|
| `Lw` | meia espessura da parede | m | double |
| `kc` | condutividade térmica | W/(m·K) | double |
| `rho` | massa específica | kg/m³ | double |
| `cp` | calor específico | J/(kg·K) | double |
| `hc` | coeficiente de convecção | W/(m²·K) | double |
| `Tinf`, `Ti` | temperatura do fluido e inicial | K | double |
| `qger` | geração interna | W/m³ | double |
| `T` | temperaturas nos nós | K | vector<double> |
| `e`, `f`, `g` | diagonais inferior, principal e superior | - | vector<double> |
| `r` | lado direito do sistema | K | vector<double> |
| `dx` | espaçamento da malha | m | double |
| `dt`, `dtr` | passo de tempo | s | double |
| `Fo`, `FoDt` | Fourier da célula | - | double |
| `Bi`, `BiDx` | Biot global e da célula | - | double |
| `lam` | autovalores da solução exata | - | vector<double> |
| `N`, `Nr` | número de nós | - | int |

## Bibliotecas

`iostream`, `fstream`, `vector`, `cmath` e `iomanip`.

## Entradas e saídas

Não há entrada: as propriedades estão na função `main`. Saídas:

- tabelas no terminal (`outputs/saida.txt`)
- `val_*.dat`: perfis numérico x exato, refinamento de malha e limite q → 0
- `real_*.dat`: campo de temperatura, centro e superfície, perfis e estacionário

## Como executar

```
g++ -std=c++17 PPC3.cpp -o ppc3
cd outputs
../ppc3
```

## Validação

**Solução exata em série** (sem geração, Bi = 1, 200 termos). Os autovalores são achados por bisseção. Refinando a malha com Fo da célula = 0,1 e comparando em Fo = 0,2:

| Nós | Erro máximo em θ | Razão |
|---|---|---|
| 11 | 6,29e-4 | |
| 21 | 1,56e-4 | 4,03 |
| 41 | 3,89e-5 | 4,01 |
| 81 | 9,72e-6 | 4,00 |

O erro cai 4 vezes quando Δx cai pela metade (com Δt proporcional a Δx²), como esperado para segunda ordem no espaço.

**Limite q → 0** (41 nós): o erro vai de 0,78 com q = 1e8 W/m³ até 3,89e-5 com q = 0, que é o mesmo erro do caso sem geração.

**Estacionário analítico** (caso UO2): `T(x) = Tinf + qL/h + q(L² - x²)/(2k)`

| Em t = 40 s | Numérico | Estacionário |
|---|---|---|
| Centro | 1274,12 K | 1274,96 K |
| Superfície | 608,26 K | 608,29 K |

## Caso do combustível

L = 4 mm, k = 3,6 W/(m·K), h = 34000 W/(m²·K), q = 3e8 W/m³ e água a 573 K. O centro chega a 95% do aumento estacionário em 17,93 s e fica cerca de 1838 K abaixo da fusão do UO2 (~3113 K).

É um modelo simplificado: geometria plana, propriedades constantes e sem folga nem revestimento.

## Referências

- CHAPRA, S. C.; CANALE, R. P. **Métodos numéricos para engenharia**. 5. ed. São Paulo: McGraw-Hill, 2008.
- GONTIJO, R. G. **Notas de aula do curso de Cálculo Numérico Aplicado**. Brasília: Universidade de Brasília, 2026.

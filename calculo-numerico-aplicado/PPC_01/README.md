# PPC 01 - Sedimentação de uma esfera com Runge-Kutta de 4ª ordem

## O que o programa faz

Calcula a velocidade de uma esfera caindo em um fluido viscoso, partindo do repouso, em baixo Reynolds. O problema está na forma adimensional:

- Stokes (Re → 0): `St dv/dt = 1 - v`
- Com a correção de Oseen: `St dv/dt = 1 - v - (3/8) Re v²`

A integração no tempo é feita com RK4 e o resultado é comparado com a solução exata de cada caso. São cinco cenários: St = 1 e St = 3 sem inércia, um passo de tempo grande (h = 2) e a correção de Oseen com Re = 1 e Re = 3.

## Variáveis

Todas as grandezas são adimensionais.

| Variável | Significado | Tipo |
|---|---|---|
| `St` | número de Stokes | double |
| `Re` | número de Reynolds da partícula | double |
| `h`, `h_bom`, `h_ruim` | passo de tempo | double |
| `t`, `tempo_final`, `tempo_total` | tempo | double |
| `v` | velocidade numérica | double |
| `v_ana` | velocidade analítica | double |
| `v_ast` | velocidade terminal com Oseen | double |
| `P`, `Q` | coeficientes da solução da equação de Riccati | double |
| `k1` a `k4` | inclinações do RK4 | double |
| `usa_oseen` | 0 = Stokes, 1 = Oseen | int |
| `contador` | número do passo, para controlar a impressão | int |

## Bibliotecas

`iostream` e `cmath`.

## Entradas e saídas

Não há entrada: os parâmetros estão na função `main`. A saída é uma tabela no terminal com tempo, velocidade numérica e velocidade exata. Uma cópia está em `outputs/saida.txt`.

## Como executar

```
g++ -std=c++17 PPC1.cpp -o ppc1
./ppc1
```

## Validação

Com h = 0,05 os valores numéricos e exatos coincidem nas seis casas impressas. Alguns pontos:

| Caso | t | RK4 | Exato |
|---|---|---|---|
| Stokes, St = 1 | 2 | 0,864665 | 0,864665 |
| Stokes, St = 3 | 5 | 0,811124 | 0,811124 |
| Oseen, Re = 1 | 2 | 0,735048 | 0,735048 |
| Oseen, Re = 3 | 5 | 0,597863 | 0,597863 |

Com h = 2 o erro fica visível, principalmente no começo:

| t | RK4 | Exato |
|---|---|---|
| 2 | 0,666667 | 0,864665 |
| 4 | 0,888889 | 0,981684 |
| 10 | 0,995885 | 0,999955 |

## Discussão

Aumentar St deixa a partícula mais lenta para chegar na velocidade terminal. Já a inércia (Re) diminui essa velocidade: sem inércia ela é 1, com Re = 1 fica em cerca de 0,775 e com Re = 3 em cerca de 0,598.

## Referências

- CHAPRA, S. C.; CANALE, R. P. **Métodos numéricos para engenharia**. 5. ed. São Paulo: McGraw-Hill, 2008.
- SOBRAL, Y. D.; OLIVEIRA, T. F.; CUNHA, F. R. On the unsteady forces during the motion of a sedimenting particle. **Powder Technology**, v. 178, p. 129-141, 2007.
- GONTIJO, R. G. **Notas de aula do curso de Cálculo Numérico Aplicado**. Brasília: Universidade de Brasília, 2026.

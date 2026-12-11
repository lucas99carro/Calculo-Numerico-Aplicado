# PPC 02 - Raízes de polinômios pelo método de Bairstow

## O que o programa faz

O método divide o polinômio por um fator quadrático `x² - rx - s` e ajusta `r` e `s` por Newton-Raphson até o resto zerar. Cada fator dá duas raízes (reais ou complexas), e o processo se repete no polinômio que sobra.

O programa tem três partes:

1. Teste com um polinômio de 7º grau de raízes conhecidas, e comparação de vários chutes iniciais.
2. Autovalores de um sistema massa-mola-amortecedor com 2 graus de liberdade.
3. Fractais de Bairstow, variando o chute inicial (r0, s0).

Os coeficientes são guardados do termo de menor grau para o de maior (`a0, a1, ..., an`).

## Variáveis

| Variável | Significado | Unidade | Tipo |
|---|---|---|---|
| `a`, `polinomio` | coeficientes do polinômio | - | vector<double> |
| `b`, `c` | coeficientes das divisões sintéticas | - | vector<double> |
| `r`, `s` | coeficientes do fator quadrático | - | double |
| `r0`, `s0` | chute inicial | - | double |
| `delta_r`, `delta_s` | correções de Newton | - | double |
| `tolerancia` | erro relativo aceito | - | double |
| `max_iteracoes` | limite de iterações | - | int |
| `raizes`, `autovalores` | raízes encontradas | 1/s no sistema mecânico | vector<complex<double>> |
| `m1`, `m2` | massas | kg | double |
| `c1`, `c2`, `c3` | amortecimentos | N·s/m | double |
| `k1`, `k2`, `k3` | rigidezes | N/m | double |
| `M`, `C`, `K` | matrizes de massa, amortecimento e rigidez | - | double[2][2] |
| `pontos` | pontos por eixo na varredura do fractal | - | int |

## Bibliotecas

`cmath`, `complex`, `cstdio`, `fstream`, `iostream`, `vector` e `algorithm`.

## Entradas e saídas

Não há entrada: os valores estão no código. Saídas:

- raízes e iterações no terminal (`outputs/saida.txt`)
- `fractal_x5_menos_1.csv` e `fractal_sistema_2gdl.csv` (r0, s0, iterações)
- duas imagens `.bmp` com os fractais (na pasta `outputs/` estão convertidas para PNG)

## Como executar

```
g++ -std=c++17 PPC2.cpp -o ppc2
cd outputs
../ppc2
```

## Validação

O polinômio de teste foi montado com as raízes -3, -2, -1, 0,5, 1, 2 e 4, e o programa recupera todas elas.

Convergência para o primeiro fator, conforme o chute:

| (r0, s0) | Iterações |
|---|---|
| (0, 0) | 10 |
| (0,5; 0,5) | 10 |
| (1, 1) | 9 |
| (-1, 2) | 1 |
| (5, -5) | 59 |
| (10, 10) | 18 |

O chute (-1, 2) converge em 1 iteração porque já é um fator exato: `x² + x - 2 = (x + 2)(x - 1)`.

## Sistema massa-mola-amortecedor

Com m1 = 2, m2 = 1, k = (300, 200, 100) e c = (4, 3, 2), o polinômio característico é

`2λ⁴ + 17λ³ + 1126λ² + 3400λ + 110000 = 0`

| Autovalores | Frequência amortecida |
|---|---|
| -3,2347 ± 20,1978i | 20,20 rad/s |
| -1,0153 ± 11,4201i | 11,42 rad/s |

Todas as partes reais são negativas, então o sistema é estável e as oscilações diminuem com o tempo. O modo de 20,20 rad/s decai mais rápido.

## Fractais

Quanto mais clara a cor, menos iterações. Preto são os chutes que não convergiram em 60 iterações: cerca de 34% dos pontos para `x⁵ - 1` e só 1 ponto para o sistema mecânico.

![Fractal de x^5 - 1](outputs/fractal_x5_menos_1.png)

![Fractal do sistema massa-mola](outputs/fractal_sistema_2gdl.png)

## Referências

- CHAPRA, S. C.; CANALE, R. P. **Métodos numéricos para engenharia**. 5. ed. São Paulo: McGraw-Hill, 2008.
- GONTIJO, R. G. **Notas de aula do curso de Cálculo Numérico Aplicado**. Brasília: Universidade de Brasília, 2026.

# PPC Surpresa - Condução de calor em uma placa (Gauss-Seidel)

## O que o programa faz

Calcula a temperatura em regime permanente de uma placa quadrada, sem geração de calor, com a borda de baixo a 100 °C e as outras três a 20 °C. Pela discretização por diferenças finitas, cada nó interno é a média dos quatro vizinhos. O sistema é resolvido por Gauss-Seidel, sem montar a matriz.

O programa roda n = 5, 10 e 20 nós internos por direção e depois um n escolhido pelo usuário.

## Variáveis

| Variável | Significado | Unidade | Tipo |
|---|---|---|---|
| `T` | temperaturas, incluindo as bordas | °C | Matriz (vector<vector<double>>) |
| `n`, `a` | nós internos por direção | - | int |
| `TOL` | tolerância | °C | double |
| `MAX_ITER` | limite de iterações | - | int |
| `erro` | maior mudança entre duas varreduras | °C | double |
| `antigo`, `diferenca` | valor anterior do nó e sua mudança | °C | double |
| `iter` | número de varreduras | - | int |
| `r`, `maior` | resíduo no nó e o maior deles | °C | double |
| `centro` | índice do nó central | - | int |

## Bibliotecas

`iostream`, `vector`, `cmath`, `fstream`, `iomanip`, `string` e `sstream`.

## Entradas e saídas

Entrada: um número inteiro (o n extra), digitado no terminal. O exemplo usado está em `inputs/n.txt`.

Saídas: resumo no terminal (`outputs/saida.txt`) e um arquivo `temperaturas_nX.dat` para cada malha, com a borda de baixo na última linha.

## Como executar

```
g++ -std=c++17 Gauss_Siedel.cpp -o placa
cd outputs
../placa < ../inputs/n.txt
```

## Validação

No centro exato da placa a solução é 40 °C: se as quatro bordas fossem aquecidas a 100 °C, cada uma contribuiria igualmente para o centro, então uma só contribui com 20 + 80/4. Para n = 5 existe um nó bem no centro e o resultado é 40,0000 °C.

| n | Iterações | Resíduo máximo | Nó impresso como central |
|---|---|---|---|
| 5 | 56 | 1,70e-6 | 40,0000 °C |
| 10 | 178 | 1,86e-6 | 42,9999 °C |
| 20 | 598 | 1,94e-6 | 41,5845 °C |
| 100 | 10676 | 2,00e-6 | 40,3295 °C |

Quando n é par não existe nó exatamente no centro. O programa mostra o nó um pouco abaixo, mais perto da borda quente, por isso o valor fica acima de 40 °C e se aproxima dele quando a malha é refinada.

## Perguntas da atividade

As respostas estão no comentário no começo do código.

## Referências

- CHAPRA, S. C.; CANALE, R. P. **Métodos numéricos para engenharia**. 5. ed. São Paulo: McGraw-Hill, 2008.
- GONTIJO, R. G. **Notas de aula do curso de Cálculo Numérico Aplicado**. Brasília: Universidade de Brasília, 2026.

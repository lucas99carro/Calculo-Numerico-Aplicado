# PPC 04 - Potências ótimas de aquecedores pelo gradiente descendente

## O que o programa faz

Uma barra tem 20 aquecedores independentes. O programa procura as potências `Q` que deixam a temperatura perto de um perfil desejado (quente no meio) sem gastar potência demais, minimizando

`J(Q) = 1/2 Σ((Ti - Td,i)/ΔTref)² + λ/2 Σ(Qi/Qref)²`

As temperaturas saem de um sistema tridiagonal (Thomas). Como J é quadrática, o passo ótimo é calculado direto, sem montar a Hessiana: são três sistemas por iteração (temperatura, gradiente e passo).

## Variáveis

| Variável | Significado | Unidade | Tipo |
|---|---|---|---|
| `L` | comprimento da barra | m | double |
| `k` | condutividade térmica | W/(m·K) | double |
| `Ac` | área da seção | m² | double |
| `Per` | perímetro da seção | m | double |
| `h` | coeficiente de convecção | W/(m²·K) | double |
| `Tinf` | temperatura ambiente | °C | double |
| `N` | número de volumes | - | int |
| `dTref`, `Qref` | escalas de temperatura e potência | K, W | double |
| `G`, `C` | condutância entre volumes e para o ambiente | W/K | double |
| `ai`, `bi`, `ci` | diagonais da matriz | W/K | vet (vector<double>) |
| `x`, `Td` | posições e temperatura desejada | m, °C | vet |
| `Q`, `T` | potências e temperaturas | W, °C | vet |
| `r`, `g` | resíduo térmico e gradiente | K, 1/W | vet |
| `p`, `z` | vetores auxiliares | - | vet |
| `lam` | peso da penalização | - | double |
| `alpha` | passo ótimo | - | double |
| `tol`, `maxiter` | tolerância e limite de iterações | - | double, int |

## Bibliotecas

`cmath`, `cstdio` e `vector`. Os gráficos são escritos direto em SVG pelo próprio programa.

## Entradas e saídas

Não há entrada: os dados são os da tabela do enunciado e estão no início do código. Saídas: resultados no terminal (`outputs/saida.txt`) e três gráficos em SVG.

## Como executar

```
g++ -std=c++17 PPC4_Lucas.cpp -o ppc4
cd outputs
../ppc4
```

## Validação

- **Q = 0:** a temperatura fica igual à ambiente (diferença máxima de 2,1e-14), como tem que ser sem fonte de calor.
- **Gradiente x diferenças finitas** (Qi = 0,5 W, λ = 0,02):

| i | Analítico | Diferenças finitas |
|---|---|---|
| 1 | 0,6430786155 | 0,6430786157 |
| 10 | 0,2883404840 | 0,2883404840 |
| 20 | 0,6430786155 | 0,6430786155 |

- **Caso base (λ = 0,02):** converge em 135 iterações, J vai de 2,5066 para 0,2200 e a norma do gradiente termina em 9,99e-7.

## Efeito de λ

| λ | Iterações | J(Q*) | Erro de temperatura [K] | Norma de Q [W] | Menor Q [W] |
|---|---|---|---|---|---|
| 0,001 | 1199 | 0,0162 | 0,47 | 5,59 | -0,89 |
| 0,02 | 135 | 0,2200 | 4,48 | 4,05 | -0,51 |
| 0,2 | 27 | 0,8924 | 13,45 | 1,98 | -0,22 |

![Perfis de temperatura](outputs/perfis_temperatura.svg)

![Potências](outputs/potencias.svg)

![Histórico de J](outputs/historico_J.svg)

## Discussão

- A temperatura de um volume depende dos vizinhos porque há condução ao longo da barra.
- `ΔTref` e `Qref` deixam os dois termos de J sem unidade, para poder somar. Aumentar λ dá mais peso para economizar potência.
- `-∇J` é direção de descida porque a variação de J nessa direção é, em primeira ordem, `-α‖∇J‖²`, que é negativa.
- Com λ maior o erro de temperatura aumenta e as potências diminuem. Também converge mais rápido.
- Apareceram potências negativas, principalmente perto das pontas. Significa resfriar aquela região. Só com resistências elétricas seria preciso impor `Qi ≥ 0`.
- Resolver com Thomas custa na ordem de N operações. Calcular a inversa seria bem mais caro e desnecessário.

## Referências

- CHAPRA, S. C.; CANALE, R. P. **Métodos numéricos para engenharia**. 5. ed. São Paulo: McGraw-Hill, 2008.
- GONTIJO, R. G. **Notas de aula do curso de Cálculo Numérico Aplicado**. Brasília: Universidade de Brasília, 2026.

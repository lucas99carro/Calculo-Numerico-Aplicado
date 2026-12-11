# Cálculo Numérico Aplicado

**Universidade de Brasília (UnB)**
Departamento de Engenharia Mecânica
Disciplina: Cálculo Numérico Aplicado
Professor: Rafael Gabler Gontijo
Aluno: Lucas Alves da Fonseca

## Sobre

Neste repositório estão os programas que fiz na disciplina. Muitos problemas de engenharia não têm solução analítica, ou têm uma que é trabalhosa demais, e aí entram os métodos numéricos. Mesmo quando existe solução exata ela é útil, porque serve para conferir se o programa está certo antes de usar o método em um caso mais difícil.

Todos os códigos são em C++ e usam só a biblioteca padrão. Os métodos foram implementados direto, sem função pronta para resolver o problema.

## Organização

```
PPC_01/          Sedimentação de uma esfera (Runge-Kutta de 4ª ordem)
PPC_02/          Raízes de polinômios (método de Bairstow) e fractais
PPC_03/          Condução transiente 1D (diferenças finitas e Thomas)
PPC_04/          Potências de aquecedores em uma barra (gradiente descendente)
PPC_Surpresa/    Calor em uma placa 2D (Gauss-Seidel)
```

Cada pasta tem o código, um README e, quando o programa gera arquivos, uma pasta `outputs/`. É preciso ter um compilador com C++17 (usei o g++ como referência).

## Bibliografia

- CHAPRA, S. C.; CANALE, R. P. **Métodos numéricos para engenharia**. 5. ed. São Paulo: McGraw-Hill, 2008.
- GONTIJO, R. G. **Notas de aula do curso de Cálculo Numérico Aplicado**. Brasília: Universidade de Brasília, 2026.

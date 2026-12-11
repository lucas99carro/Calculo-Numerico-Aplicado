// Lucas Alves da Fonseca
// 202015821


#include <iostream>
#include <cmath>
using namespace std;


// FUNÇÕES DAS EQUAÇÕES DIFERENCIAIS (f(t, v) = dv/dt)

// Equação governante para o limite assintótico Re -> 0 (Regime de Stokes)
double f_stokes(double v, double St) {
    return (1.0 - v) / St;
}

// Equação governante para Re != 0 com a correção quadrática de Oseen
double f_oseen(double v, double St, double Re) {
    return (1.0 - v - (3.0 / 8.0) * Re * (v * v)) / St;
}


// FUNÇÕES DAS SOLUÇÕES ANALÍTICAS (EXATAS PARA COMPARAÇÃO)


// Solução exata pelo método dos fatores integrantes
double analitica_stokes(double t, double St) {
    return 1.0 - exp(-t / St);
}

// Solução exata da equação de Ricatti para a correção de Oseen
double analitica_oseen(double t, double St, double Re) {
    // Fórmulas dos coeficientes P, Q e v* dados no documento
    double v_ast = (-1.0 + sqrt(1.0 + 1.5 * Re)) / (0.75 * Re);
    double Q = (3.0 / (8.0 * St)) * Re;
    double P = -(3.0 / (4.0 * St)) * Re * v_ast - (1.0 / St);
    
    double termo1 = Q / P;
    double termo2 = (-1.0 / v_ast - Q / P) * exp(-P * t);
    
    return v_ast + 1.0 / (termo1 + termo2);
}

// MÉTODO NUMÉRICO: RUNGE-KUTTA DE 4ª ORDEM (RK4)


// Função que calcula apenas UM passo de tempo do RK4
double passo_rk4(double v, double h, double St, double Re, int usa_oseen) {
    double k1, k2, k3, k4;
    
    // Relações de recorrência do algoritmo RK4
    if (usa_oseen == 0) {
        k1 = f_stokes(v, St);
        k2 = f_stokes(v + 0.5 * k1 * h, St);
        k3 = f_stokes(v + 0.5 * k2 * h, St);
        k4 = f_stokes(v + k3 * h, St);
    } else {
        k1 = f_oseen(v, St, Re);
        k2 = f_oseen(v + 0.5 * k1 * h, St, Re);
        k3 = f_oseen(v + 0.5 * k2 * h, St, Re);
        k4 = f_oseen(v + k3 * h, St, Re);
    }
        
    // Retorna o valor da velocidade no próximo passo de tempo
    return v + (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
}


// FUNÇÃO QUE RODA A SIMULAÇÃO E MOSTRA NA TELA


void simular_e_imprimir(double St, double Re, double h, double tempo_final, int usa_oseen) {
    double t = 0.0;
    double v = 0.0; // Condição inicial: velocidade começa em 0
    double v_ana = 0.0;
    int contador = 0; // Usado para não imprimir todos os milhares de passos na tela
    
    cout << "Tempo | Numérico (RK4) | Analítico (Exato)\n";
    cout << "------------------------------------------\n";
    
    // Laço de repetição (while) simples para avançar o tempo
    while (t <= tempo_final) {
        
        // Calcula a solução matemática exata para o tempo atual
        if (usa_oseen == 0) {
            v_ana = analitica_stokes(t, St);
        } else {
            v_ana = analitica_oseen(t, St, Re);
        }
        
        // Imprime na tela apenas a cada 10 passos para não poluir o terminal
        // com passo grande sao poucos pontos, entao mostra todos
        if (contador % 10 == 0 || h >= 1.0) {
            cout << t << " | " << v << " | " << v_ana << "\n";
        }
        
        // Atualiza a velocidade usando o método numérico RK4
        v = passo_rk4(v, h, St, Re, usa_oseen);
        
        // Avança o tempo e o contador
        t = t + h;
        contador = contador + 1;
    }
    cout << "\n";
}

// FUNÇÃO PRINCIPAL: EXECUTA AS TAREFAS DO PPC

int main() {
    double tempo_total = 10.0;
    double h_bom = 0.05; // Passo de tempo pequeno (boa precisão)
    
    // Etapa 1: Comparar Re -> 0 para diferentes números de Stokes
    cout << "CENARIO 1: Regime de Stokes (Re = 0) com St = 1.0\n";
    simular_e_imprimir(1.0, 0.0, h_bom, tempo_total, 0);
    
    cout << "CENARIO 2: Regime de Stokes (Re = 0) com St = 3.0\n";
    cout << "Demora mais para a velocidade estabilizar.\n";
    simular_e_imprimir(3.0, 0.0, h_bom, tempo_total, 0);
    
    // Etapa 2: Variação do passo temporal (h) para mostrar o erro numérico
    double h_ruim = 2.0; 
    cout << "CENARIO 3: Regime de Stokes com passo de tempo RUIM (h = 2.0)\n";
    cout << "O valor numerico se afasta do valor exato!\n";
    simular_e_imprimir(1.0, 0.0, h_ruim, tempo_total, 0);
    
    // Etapas 3 e 4: Caso com Efeito Inercial (Re != 0) validado com a solucao exata
    cout << "CENARIO 4: Correcao de Oseen (Re = 1.0) com St = 1.0\n";
    simular_e_imprimir(1.0, 1.0, h_bom, tempo_total, 1);
    
    // Etapa 5: Desvio em relação ao regime assintótico
    cout << "CENARIO 5: Correcao de Oseen com Inercia alta (Re = 3.0)\n";
    cout << "A velocidade terminal alcancada e menor.\n";
    simular_e_imprimir(1.0, 3.0, h_bom, tempo_total, 1);
    
    return 0;
}
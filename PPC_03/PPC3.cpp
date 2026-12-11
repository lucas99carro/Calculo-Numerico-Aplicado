// PPC #3 - Conducao transiente 1D em parede plana com geracao interna
// Calculo Numerico Aplicado
//
// O que o programa faz:
//   1) resolve o problema SEM geracao por diferencas finitas (esquema implicito)
//      usando o algoritmo de Thomas e compara com a solucao exata (serie de autofuncoes)
//   2) liga a geracao interna e confere o limite q -> 0, alem do regime estacionario analitico
//   3) gera arquivos .dat pra fazer os graficos (ver plot_ppc3.py)
//   4) roda um caso com valores realistas de combustivel nuclear (UO2)
//


#include <iostream>
#include <fstream>
#include <vector>
#include <cmath>
#include <iomanip>
using namespace std;

const double PI = 3.14159265358979323846;

// ---------- propriedades do problema (globais, mudo de um caso pra outro) ----------
double Lw;     // meia espessura da parede (m)
double kc;     // condutividade termica (W/mK)
double rho;    // massa especifica (kg/m3)
double cp;     // calor especifico (J/kgK)
double hc;     // coef. de conveccao (W/m2K)
double Tinf;   // temperatura do fluido (K)
double Ti;     // temperatura inicial (K)
double qger;   // geracao interna de calor (W/m3)

// difusividade termica alfa = k/(rho*cp)
double alfa() { return kc / (rho * cp); }


//  ALGORITMO DE THOMAS (matriz tridiagonal)
//  e = diagonal inferior, f = diagonal principal, g = diagonal superior
//  e[0] nao e usado e g[n-1] tambem nao


// decomposicao LU (so mexe na matriz, nao precisa do vetor b)
void decomposicaoLU(vector<double> &e, vector<double> &f, vector<double> &g, int n) {
    for (int k = 1; k < n; k++) {
        e[k] = e[k] / f[k - 1];            // fator de eliminacao (vira o L)
        f[k] = f[k] - e[k] * g[k - 1];     // novo pivo (diagonal do U)
    }
}

// resolve usando a matriz ja decomposta
// r = lado direito (e modificado), x = solucao
void resolveThomas(const vector<double> &e, const vector<double> &f, const vector<double> &g,
                   vector<double> r, vector<double> &x, int n) {
    // substituicao progressiva: calcula {d}
    for (int k = 1; k < n; k++) {
        r[k] = r[k] - e[k] * r[k - 1];
    }
    // substituicao regressiva: calcula {x}
    x[n - 1] = r[n - 1] / f[n - 1];
    for (int k = n - 2; k >= 0; k--) {
        x[k] = (r[k] - g[k] * x[k + 1]) / f[k];
    }
}

//  MONTAGEM DO SISTEMA (esquema implicito)
//  Fo = alfa*dt/dx^2   e   BiDx = h*dx/k  (Biot da celula, nao o Biot global!)

void montaMatriz(vector<double> &e, vector<double> &f, vector<double> &g,
                 int n, double Fo, double BiDx) {
    // no 0 (simetria): (1+2Fo)T0 - 2Fo T1
    e[0] = 0.0;
    f[0] = 1.0 + 2.0 * Fo;
    g[0] = -2.0 * Fo;
    // nos internos: -Fo T(i-1) + (1+2Fo) Ti - Fo T(i+1)
    for (int i = 1; i < n - 1; i++) {
        e[i] = -Fo;
        f[i] = 1.0 + 2.0 * Fo;
        g[i] = -Fo;
    }
    // ultimo no (conveccao): -2Fo T(n-2) + (1+2Fo+2Fo*BiDx) T(n-1)
    e[n - 1] = -2.0 * Fo;
    f[n - 1] = 1.0 + 2.0 * Fo + 2.0 * Fo * BiDx;
    g[n - 1] = 0.0;
}

// lado direito: T^p + A em todos os nos, e no ultimo ainda soma 2*Fo*BiDx*Tinf
// obs: no pdf aparece A = qponto/(rho*cp), mas pra bater a dimensao tem que ser
// A = qponto*dt/(rho*cp) (= Fo*qponto*dx^2/k, que e o que aparece no vetor b do nó 7)
void montaLadoDireito(vector<double> &r, const vector<double> &T, int n,
                      double Fo, double BiDx, double dx) {
    double A = Fo * qger * dx * dx / kc;
    for (int i = 0; i < n; i++) r[i] = T[i] + A;
    r[n - 1] += 2.0 * Fo * BiDx * Tinf;
}


//  EVOLUCAO NO TEMPO
//  avanca "passos" passos de tempo dt a partir do campo T (que e atualizado)

void evolui(vector<double> &T, int n, double dt, int passos) {
    double dx = Lw / (n - 1);
    double Fo = alfa() * dt / (dx * dx);
    double BiDx = hc * dx / kc;

    vector<double> e(n), f(n), g(n), r(n), Tnovo(n);
    montaMatriz(e, f, g, n, Fo, BiDx);
    decomposicaoLU(e, f, g, n);       // a matriz nao muda no tempo, entao decompoe so uma vez

    for (int p = 0; p < passos; p++) {
        montaLadoDireito(r, T, n, Fo, BiDx, dx);
        resolveThomas(e, f, g, r, Tnovo, n);
        T = Tnovo;
    }
}


//  SOLUCAO EXATA (sem geracao)
//  theta = soma Cn cos(lam_n x*) exp(-lam_n^2 Fo)   com  lam tan(lam) = Bi


// g(lam) = lam*sin(lam) - Bi*cos(lam)  (mesma raiz de lam = Bi cot(lam), sem o problema da tangente)
double funcLambda(double lam, double Bi) {
    return lam * sin(lam) - Bi * cos(lam);
}

// bissecao no intervalo [a,b] (mesmo metodo da atividade 1)
double bissecaoLambda(double a, double b, double Bi) {
    double fa = funcLambda(a, Bi);
    for (int it = 0; it < 100; it++) {
        double m = 0.5 * (a + b);
        double fm = funcLambda(m, Bi);
        if (fa * fm <= 0.0) {
            b = m;
        } else {
            a = m;
            fa = fm;
        }
    }
    return 0.5 * (a + b);
}

// calcula os nt primeiros autovalores. A n-esima raiz esta em (n*pi, n*pi + pi/2), n = 0,1,2,...
void autovalores(double Bi, int nt, vector<double> &lam) {
    lam.resize(nt);
    for (int n = 0; n < nt; n++) {
        lam[n] = bissecaoLambda(n * PI, n * PI + PI / 2.0, Bi);
    }
}

// theta exato em x* e Fo
double thetaExato(double xs, double Fo, const vector<double> &lam) {
    double soma = 0.0;
    for (size_t n = 0; n < lam.size(); n++) {
        double l = lam[n];
        double Cn = 4.0 * sin(l) / (2.0 * l + sin(2.0 * l));
        soma += Cn * cos(l * xs) * exp(-l * l * Fo);
    }
    return soma;
}


//  SOLUCAO ESTACIONARIA ANALITICA (com geracao)
//  T(x) = Tinf + q L/h + q (L^2 - x^2)/(2k)

double TestacionarioAnalitico(double x) {
    return Tinf + qger * Lw / hc + qger * (Lw * Lw - x * x) / (2.0 * kc);
}

// ---------- maior erro absoluto em theta entre numerico e exato ----------
// roda a simulacao com n nos, Fo da celula = FoDt, ate o Fo global = FoAlvo
double erroMaxTheta(int n, double FoDt, double FoAlvo, const vector<double> &lam) {
    double dx = Lw / (n - 1);
    double dt = FoDt * dx * dx / alfa();
    int passos = (int)round(FoAlvo * Lw * Lw / (alfa() * dt));

    vector<double> T(n, Ti);
    evolui(T, n, dt, passos);

    double erroMax = 0.0;
    for (int i = 0; i < n; i++) {
        double xs = (double)i / (n - 1);
        double thNum = (T[i] - Tinf) / (Ti - Tinf);
        double thEx = thetaExato(xs, FoAlvo, lam);
        if (fabs(thNum - thEx) > erroMax) erroMax = fabs(thNum - thEx);
    }
    return erroMax;
}

int main() {
    cout << scientific << setprecision(4);


    //  PARTE 1 - VALIDACAO SEM GERACAO

    // propriedades tipo UO2, so que com h escolhido pra dar Bi = 1
    Lw = 0.01;  kc = 3.6;  rho = 10400.0;  cp = 300.0;
    Tinf = 300.0;  Ti = 1000.0;  qger = 0.0;
    double Bi = 1.0;
    hc = Bi * kc / Lw;

    cout << "===== PARTE 1: VALIDACAO (sem geracao) =====\n";
    cout << "L = " << Lw << " m | k = " << kc << " | alfa = " << alfa()
         << " m2/s | h = " << hc << " | Bi = " << Bi << endl;

    vector<double> lam;
    autovalores(Bi, 200, lam);
    cout << "Primeiros autovalores: " << fixed << setprecision(6)
         << lam[0] << ", " << lam[1] << ", " << lam[2] << endl;

    int N = 41;
    double FoDt = 0.1;   // Fo da celula

    // erro em varios instantes
    cout << "\nN = " << N << " nos, Fo_dt = " << FoDt << "\n";
    cout << setw(8) << "Fo" << setw(16) << "erro max theta" << endl;
    double Fos[6] = {0.02, 0.05, 0.1, 0.2, 0.5, 1.0};
    for (int j = 0; j < 6; j++) {
        cout << fixed << setprecision(3) << setw(8) << Fos[j] << scientific << setprecision(4)
             << setw(16) << erroMaxTheta(N, FoDt, Fos[j], lam) << endl;
    }

    // arquivo com perfis numerico x exato
    {
        double FoPerfil[4] = {0.05, 0.2, 0.5, 1.0};
        double dx = Lw / (N - 1);
        double dt = FoDt * dx * dx / alfa();
        vector<double> T(N, Ti);
        int passosAnt = 0;
        vector<vector<double> > thNum(4, vector<double>(N));
        for (int j = 0; j < 4; j++) {
            int passosAlvo = (int)round(FoPerfil[j] * Lw * Lw / (alfa() * dt));
            evolui(T, N, dt, passosAlvo - passosAnt);
            passosAnt = passosAlvo;
            for (int i = 0; i < N; i++) thNum[j][i] = (T[i] - Tinf) / (Ti - Tinf);
        }
        ofstream arq("val_perfis.dat");
        arq << "# x* | (theta_num theta_exato) para Fo = 0.05 0.2 0.5 1.0\n";
        for (int i = 0; i < N; i++) {
            double xs = (double)i / (N - 1);
            arq << fixed << setprecision(6) << xs;
            for (int j = 0; j < 4; j++)
                arq << " " << thNum[j][i] << " " << thetaExato(xs, FoPerfil[j], lam);
            arq << "\n";
        }
        arq.close();
    }

    // estudo de refinamento de malha (Fo da celula fixo -> dt cai junto com dx^2)
    cout << "\nRefinamento de malha (Fo_dt = 0.1 fixo, Fo = 0.2):\n";
    cout << setw(6) << "N" << setw(16) << "erro max" << setw(16) << "razao" << endl;
    ofstream arqConv("val_convergencia.dat");
    arqConv << "# N dx erro\n";
    int Ns[4] = {11, 21, 41, 81};
    double erroAnt = 0.0;
    for (int j = 0; j < 4; j++) {
        double err = erroMaxTheta(Ns[j], FoDt, 0.2, lam);
        cout << setw(6) << Ns[j] << scientific << setprecision(4) << setw(16) << err;
        if (j > 0) cout << setw(16) << fixed << setprecision(3) << erroAnt / err;
        cout << endl;
        arqConv << Ns[j] << " " << Lw / (Ns[j] - 1) << " " << scientific << err << "\n";
        erroAnt = err;
    }
    arqConv.close();

    // efeito do passo de tempo (malha fixa): mostra que o erro de tempo e de 1a ordem
    cout << "\nEfeito do passo de tempo (N = 81, Fo = 0.2):\n";
    cout << setw(8) << "Fo_dt" << setw(16) << "erro max" << endl;
    double FoDts[4] = {0.4, 0.2, 0.1, 0.05};
    for (int j = 0; j < 4; j++) {
        cout << fixed << setprecision(3) << setw(8) << FoDts[j] << scientific << setprecision(4)
             << setw(16) << erroMaxTheta(81, FoDts[j], 0.2, lam) << endl;
    }


    //  PARTE 2 - COM GERACAO

    cout << "\n===== PARTE 2: LIMITE q -> 0 =====\n";
    cout << "(compara com a solucao exata SEM geracao, N = 41, Fo = 0.2)\n";
    cout << setw(14) << "q (W/m3)" << setw(18) << "max|th_num-th_ex|" << endl;
    ofstream arqQ("val_limite_q.dat");
    arqQ << "# q erro\n";
    double qs[7] = {1e8, 1e6, 1e4, 1e2, 1.0, 1e-2, 0.0};
    for (int j = 0; j < 7; j++) {
        qger = qs[j];
        double err = erroMaxTheta(N, FoDt, 0.2, lam);
        cout << scientific << setprecision(2) << setw(14) << qs[j]
             << setprecision(4) << setw(18) << err << endl;
        arqQ << qs[j] << " " << err << "\n";
    }
    arqQ.close();
    qger = 0.0;


    //  PARTE 3 - CASO REALISTA: combustivel UO2 de reator PWR

    // valores pesquisados (ordem de grandeza):
    //   k UO2 ~ 3.6 W/mK (usado em codigos de subcanal de PWR)
    //   rho ~ 10400 kg/m3 (UO2 sinterizado, ~95% da densidade teorica)
    //   cp ~ 300 J/kgK (a 298 K e ~235, e aumenta com a temperatura)
    //   h agua PWR = 2e4 a 1e5 W/m2K -> uso 3.4e4
    //   T da agua ~ 300 C = 573 K
    //   q''' ~ 3e8 W/m3 (potencia linear ~30 kW/m e raio de pelota ~5 mm da 3.8e8)
    //   temperatura de fusao do UO2 ~ 2840 C
    // obs: modelo simplificado (placa, propriedades constantes, sem gap/revestimento)
    Lw = 0.004;  kc = 3.6;  rho = 10400.0;  cp = 300.0;
    hc = 3.4e4;  Tinf = 573.0;  Ti = 573.0;  qger = 3.0e8;

    int Nr = 81;
    double dtr = 1e-3;                 // passo de tempo (s)
    double tFinal = 40.0;              // s
    int passosTotal = (int)round(tFinal / dtr);
    double dxr = Lw / (Nr - 1);

    cout << "\n===== PARTE 3: CASO REALISTA (UO2) =====\n";
    cout << fixed << setprecision(4);
    cout << "L = " << Lw << " m | alfa = " << scientific << alfa() << " m2/s"
         << " | Bi = " << fixed << hc * Lw / kc
         << " | Fo_dt = " << alfa() * dtr / (dxr * dxr)
         << " | t* = L^2/alfa = " << Lw * Lw / alfa() << " s\n";
    cout << "q = " << scientific << qger << " W/m3 | h = " << hc << " W/m2K\n";

    vector<double> T(Nr, Ti);
    ofstream arqCampo("real_campo.dat");
    ofstream arqCentro("real_centro.dat");
    arqCampo << "# t(s) T_0 ... T_(N-1)   (no 0 = centro)\n";
    arqCentro << "# t(s) T_centro T_superficie\n";

    // instantes dos perfis
    double tPerfis[7] = {0.1, 0.5, 1.0, 2.0, 5.0, 10.0, 40.0};
    vector<vector<double> > perfis(7, vector<double>(Nr));
    int proxPerfil = 0;

    int amostra = passosTotal / 400;   // 400 linhas no campo
    for (int p = 0; p <= passosTotal; p++) {
        double t = p * dtr;
        if (p % amostra == 0) {
            arqCampo << fixed << setprecision(5) << t;
            for (int i = 0; i < Nr; i++) arqCampo << " " << setprecision(3) << T[i];
            arqCampo << "\n";
            arqCentro << fixed << setprecision(5) << t << " " << setprecision(4)
                      << T[0] << " " << T[Nr - 1] << "\n";
        }
        if (proxPerfil < 7 && p == (int)round(tPerfis[proxPerfil] / dtr)) {
            perfis[proxPerfil] = T;
            proxPerfil++;
        }
        if (p < passosTotal) evolui(T, Nr, dtr, 1);   // 1 passo (re-decompoe a cada passo, mas e barato)
    }
    arqCampo.close();
    arqCentro.close();

    ofstream arqPerf("real_perfis.dat");
    arqPerf << "# x(mm) | T(K) em t = 0.1 0.5 1 2 5 10 40 s\n";
    for (int i = 0; i < Nr; i++) {
        arqPerf << fixed << setprecision(5) << 1000.0 * i * dxr;
        for (int j = 0; j < 7; j++) arqPerf << " " << setprecision(3) << perfis[j][i];
        arqPerf << "\n";
    }
    arqPerf.close();

    // comparacao com o estacionario analitico em t = 40 s
    double erroEst = 0.0;
    ofstream arqEst("real_estacionario.dat");
    arqEst << "# x(mm) T_num T_analitico\n";
    for (int i = 0; i < Nr; i++) {
        double x = i * dxr;
        double Ta = TestacionarioAnalitico(x);
        arqEst << fixed << setprecision(5) << 1000.0 * x << " " << setprecision(4)
               << T[i] << " " << Ta << "\n";
        if (fabs(T[i] - Ta) > erroEst) erroEst = fabs(T[i] - Ta);
    }
    arqEst.close();

    cout << fixed << setprecision(2);
    cout << "\nEm t = " << tFinal << " s:\n";
    cout << "  T centro numerico      = " << T[0] << " K  (" << T[0] - 273.15 << " C)\n";
    cout << "  T centro estacionario  = " << TestacionarioAnalitico(0.0) << " K\n";
    cout << "  T superficie numerica  = " << T[Nr - 1] << " K\n";
    cout << "  T superficie estac.    = " << TestacionarioAnalitico(Lw) << " K\n";
    cout << "  maior diferenca em relacao ao estacionario = " << scientific << setprecision(3)
         << erroEst << " K\n";
    cout << fixed << setprecision(1);
    cout << "  folga ate a fusao do UO2 (~3113 K): " << 3113.0 - TestacionarioAnalitico(0.0) << " K\n";

    // tempo pra o centro chegar a 95% do aumento estacionario
    {
        double alvo = Ti + 0.95 * (TestacionarioAnalitico(0.0) - Ti);
        vector<double> T2(Nr, Ti);
        double tAchou = -1.0;
        for (int p = 1; p <= passosTotal; p++) {
            evolui(T2, Nr, dtr, 1);
            if (T2[0] >= alvo) { tAchou = p * dtr; break; }
        }
        cout << "  tempo pro centro atingir 95% do aumento estacionario: " << setprecision(2)
             << tAchou << " s\n";
    }

    cout << "\nArquivos gerados: val_*.dat e real_*.dat (rodar plot_ppc3.py pra ver os graficos)\n";
    return 0;
}

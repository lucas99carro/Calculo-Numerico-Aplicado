// PPC #4 - aclive maximo (gradiente descendente com passo otimo)
// barra aquecida por N aquecedores
// Nome: Lucas Alves da Fonseca/Matrícula: 202015821
// (gera 3 graficos em .svg, abrir no navegador)

#include <cmath>
#include <cstdio>
#include <vector>

using namespace std;
typedef vector<double> vet;

// dados da tabela 3
const double L = 0.30;
const double k = 50.0;
const double Ac = 1.0e-4;
const double Per = 0.040;
const double h = 20.0;
const double Tinf = 25.0;
const int N = 20;
const double dTref = 60.0;
const double Qref = 1.0;

const double tol = 1e-6;
const int maxiter = 10000;

double dx, G, C;
vet x, Td;
// diagonais de A
vet ai, bi, ci;

double dot(const vet &u, const vet &v) {
    double s = 0;
    for (int i = 0; i < (int)u.size(); i++) s += u[i] * v[i];
    return s;
}

// grafico de linhas escrito direto em svg 
// X[c], Y[c] = pontos da curva c; se logy, eixo y em escala log
void grafico(const char *arq, const char *titulo, const char *xlab, const char *ylab,
             const vector<vet> &X, const vector<vet> &Y, const vector<const char *> &nomes,
             bool logy, bool primeiraTracejada) {
    const double W = 700, Hh = 450, ml = 70, mr = 20, mt = 40, mb = 55;
    const char *cores[4] = {"#000000", "#1f77b4", "#d62728", "#2ca02c"};
    int nc = X.size();

    vector<vet> Yp = Y;
    double xmin = 1e300, xmax = -1e300, ymin = 1e300, ymax = -1e300;
    for (int c = 0; c < nc; c++)
        for (int i = 0; i < (int)X[c].size(); i++) {
            if (logy) Yp[c][i] = log10(Y[c][i]);
            xmin = fmin(xmin, X[c][i]);
            xmax = fmax(xmax, X[c][i]);
            ymin = fmin(ymin, Yp[c][i]);
            ymax = fmax(ymax, Yp[c][i]);
        }
    if (logy) {
        ymin = floor(ymin);
        ymax = ceil(ymax);
    } else {
        double folga = 0.05 * (ymax - ymin);
        ymin -= folga;
        ymax += folga;
    }

    FILE *f = fopen(arq, "w");
    fprintf(f, "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"%g\" height=\"%g\" "
               "font-family=\"sans-serif\" font-size=\"12\">\n", W, Hh);
    fprintf(f, "<rect width=\"%g\" height=\"%g\" fill=\"white\"/>\n", W, Hh);
    fprintf(f, "<text x=\"%g\" y=\"22\" text-anchor=\"middle\" font-size=\"15\">%s</text>\n", W / 2, titulo);

    // moldura
    fprintf(f, "<rect x=\"%g\" y=\"%g\" width=\"%g\" height=\"%g\" fill=\"none\" stroke=\"black\"/>\n",
            ml, mt, W - ml - mr, Hh - mt - mb);

    // marcas do eixo x
    for (int t = 0; t <= 5; t++) {
        double v = xmin + (xmax - xmin) * t / 5.0;
        double px = ml + (v - xmin) / (xmax - xmin) * (W - ml - mr);
        fprintf(f, "<line x1=\"%.2f\" y1=\"%g\" x2=\"%.2f\" y2=\"%g\" stroke=\"#dddddd\"/>\n", px, mt, px, Hh - mb);
        fprintf(f, "<text x=\"%.2f\" y=\"%g\" text-anchor=\"middle\">%.4g</text>\n", px, Hh - mb + 16, v);
    }
    // marcas do eixo y
    if (logy) {
        for (int e = (int)ymin; e <= (int)ymax; e++) {
            double py = Hh - mb - (e - ymin) / (ymax - ymin) * (Hh - mt - mb);
            fprintf(f, "<line x1=\"%g\" y1=\"%.2f\" x2=\"%g\" y2=\"%.2f\" stroke=\"#dddddd\"/>\n", ml, py, W - mr, py);
            fprintf(f, "<text x=\"%g\" y=\"%.2f\" text-anchor=\"end\">1e%d</text>\n", ml - 6, py + 4, e);
        }
    } else {
        for (int t = 0; t <= 5; t++) {
            double v = ymin + (ymax - ymin) * t / 5.0;
            double py = Hh - mb - (v - ymin) / (ymax - ymin) * (Hh - mt - mb);
            fprintf(f, "<line x1=\"%g\" y1=\"%.2f\" x2=\"%g\" y2=\"%.2f\" stroke=\"#dddddd\"/>\n", ml, py, W - mr, py);
            fprintf(f, "<text x=\"%g\" y=\"%.2f\" text-anchor=\"end\">%.3g</text>\n", ml - 6, py + 4, v);
        }
    }
    fprintf(f, "<text x=\"%g\" y=\"%g\" text-anchor=\"middle\">%s</text>\n", (ml + W - mr) / 2, Hh - 12.0, xlab);
    fprintf(f, "<text transform=\"translate(16,%g) rotate(-90)\" text-anchor=\"middle\">%s</text>\n",
            (mt + Hh - mb) / 2, ylab);

    // curvas
    for (int c = 0; c < nc; c++) {
        fprintf(f, "<polyline fill=\"none\" stroke=\"%s\" stroke-width=\"1.8\"%s points=\"", cores[c % 4],
                (c == 0 && primeiraTracejada) ? " stroke-dasharray=\"6,4\"" : "");
        for (int i = 0; i < (int)X[c].size(); i++) {
            double px = ml + (X[c][i] - xmin) / (xmax - xmin) * (W - ml - mr);
            double py = Hh - mb - (Yp[c][i] - ymin) / (ymax - ymin) * (Hh - mt - mb);
            fprintf(f, "%.2f,%.2f ", px, py);
        }
        fprintf(f, "\"/>\n");
    }

    // legenda
    for (int c = 0; c < nc; c++) {
        double ly = mt + 18 + 16 * c;
        fprintf(f, "<line x1=\"%g\" y1=\"%g\" x2=\"%g\" y2=\"%g\" stroke=\"%s\" stroke-width=\"2\"%s/>\n",
                W - mr - 150, ly - 4, W - mr - 125, ly - 4, cores[c % 4],
                (c == 0 && primeiraTracejada) ? " stroke-dasharray=\"6,4\"" : "");
        fprintf(f, "<text x=\"%g\" y=\"%g\">%s</text>\n", W - mr - 118, ly, nomes[c]);
    }
    fprintf(f, "</svg>\n");
    fclose(f);
}

// monta os coeficientes e o perfil desejado
void inicializa() {
    dx = L / N;
    G = k * Ac / dx;
    C = h * Per * dx;

    x.assign(N, 0);
    Td.assign(N, 0);
    ai.assign(N, -G);
    bi.assign(N, 2 * G + C);
    ci.assign(N, -G);
    bi[0] = G + C;
    bi[N - 1] = G + C;

    for (int i = 0; i < N; i++) {
        x[i] = (i + 0.5) * dx;
        double arg = (x[i] - L / 2) / (0.20 * L);
        Td[i] = Tinf + 60.0 * exp(-arg * arg);
    }
}

// Thomas: resolve A y = d
vet thomas(const vet &d) {
    vet cp(N), dp(N), y(N);
    cp[0] = ci[0] / bi[0];
    dp[0] = d[0] / bi[0];
    for (int i = 1; i < N; i++) {
        double den = bi[i] - ai[i] * cp[i - 1];
        cp[i] = ci[i] / den;
        dp[i] = (d[i] - ai[i] * dp[i - 1]) / den;
    }
    y[N - 1] = dp[N - 1];
    for (int i = N - 2; i >= 0; i--)
        y[i] = dp[i] - cp[i] * y[i + 1];
    return y;
}

// A T = Q + C*Tinf
vet temperaturas(const vet &Q) {
    vet rhs(N);
    for (int i = 0; i < N; i++) rhs[i] = Q[i] + C * Tinf;
    return thomas(rhs);
}

double funcaoJ(const vet &Q, double lam) {
    vet T = temperaturas(Q);
    vet r(N);
    for (int i = 0; i < N; i++) r[i] = T[i] - Td[i];
    return 0.5 * dot(r, r) / (dTref * dTref) + 0.5 * lam * dot(Q, Q) / (Qref * Qref);
}

vet gradiente(const vet &Q, double lam) {
    vet T = temperaturas(Q);
    vet r(N);
    for (int i = 0; i < N; i++) r[i] = T[i] - Td[i];
    for (int i = 0; i < N; i++) r[i] /= dTref * dTref;
    vet p = thomas(r);  // A p = r/dTref^2
    vet g(N);
    for (int i = 0; i < N; i++) g[i] = p[i] + lam * Q[i] / (Qref * Qref);
    return g;
}

struct Resultado {
    vet Q, T, histJ;
    double J0, J, gnorm;
    int iter;
    bool conv;
};

Resultado aclive(double lam) {
    Resultado R;
    vet Q(N, 0.0);
    R.J0 = funcaoJ(Q, lam);
    R.conv = false;
    int it = 0;

    while (it < maxiter) {
        vet T = temperaturas(Q);
        vet r(N), rs(N);
        for (int i = 0; i < N; i++) {
            r[i] = T[i] - Td[i];
            rs[i] = r[i] / (dTref * dTref);
        }
        vet p = thomas(rs);
        vet g(N);
        for (int i = 0; i < N; i++) g[i] = p[i] + lam * Q[i] / (Qref * Qref);

        double J = 0.5 * dot(r, r) / (dTref * dTref) + 0.5 * lam * dot(Q, Q) / (Qref * Qref);
        double ng = sqrt(dot(g, g));
        R.histJ.push_back(J);

        if (ng < tol) {
            R.conv = true;
            R.gnorm = ng;
            break;
        }

        vet z = thomas(g);
        double gg = dot(g, g);
        double alpha = gg / (dot(z, z) / (dTref * dTref) + lam * gg / (Qref * Qref));
        for (int i = 0; i < N; i++) Q[i] -= alpha * g[i];
        it++;
    }

    R.iter = it;
    R.Q = Q;
    R.T = temperaturas(Q);
    R.J = funcaoJ(Q, lam);
    vet gf = gradiente(Q, lam);
    R.gnorm = sqrt(dot(gf, gf));
    return R;
}

int main() {
    inicializa();

    // teste Q = 0
    {
        vet Q0(N, 0.0);
        vet T = temperaturas(Q0);
        double maxdif = 0;
        for (int i = 0; i < N; i++)
            maxdif = fmax(maxdif, fabs(T[i] - Tinf));
        printf("Teste Q=0: max|Ti - Tinf| = %.3e\n\n", maxdif);
    }

    // conferindo o gradiente por diferencas finitas
    {
        double lam = 0.02, eps = 1e-5;
        vet Q(N, 0.5);
        vet g = gradiente(Q, lam);
        int comps[3] = {0, 9, 19};
        printf("Gradiente (Qi = 0.5, lambda = 0.02)\n");
        printf("  i    analitico       dif. finitas    erro\n");
        for (int c = 0; c < 3; c++) {
            int i = comps[c];
            vet Qm = Q, Qp = Q;
            Qp[i] += eps;
            Qm[i] -= eps;
            double fd = (funcaoJ(Qp, lam) - funcaoJ(Qm, lam)) / (2 * eps);
            printf(" %2d  %14.10f  %14.10f  %.2e\n", i + 1, g[i], fd, fabs(g[i] - fd));
        }
        printf("\n");
    }

    // caso base
    Resultado base = aclive(0.02);
    printf("Caso base (lambda = 0.02)\n");
    printf("convergiu: %s, iteracoes: %d\n", base.conv ? "sim" : "nao", base.iter);
    printf("J(Q0) = %.8f\n", base.J0);
    printf("J(Q*) = %.8f\n", base.J);
    printf("norma do gradiente em Q* = %.3e\n", base.gnorm);
    printf("Q* =\n");
    for (int i = 0; i < N; i++) printf("  Q%02d = %+.6f\n", i + 1, base.Q[i]);
    printf("\n");

    // estudo de lambda
    double lams[3] = {0.001, 0.02, 0.2};
    printf("lambda   iter   J(Q*)      E_T [K]   ||Q||2 [W]  minQ [W]\n");


    Resultado res[3];
    for (int c = 0; c < 3; c++) {
        res[c] = aclive(lams[c]);
        double soma = 0, qmin = 1e30;
        for (int i = 0; i < N; i++) {
            double e = res[c].T[i] - Td[i];
            soma += e * e;
            if (res[c].Q[i] < qmin) qmin = res[c].Q[i];
        }
        double ET = sqrt(soma / N);
        printf("%-7g %5d  %9.6f  %8.4f  %9.4f  %9.4f\n", lams[c], res[c].iter,
               res[c].J, ET, sqrt(dot(res[c].Q, res[c].Q)), qmin);
    }

    // graficos
    vector<const char *> nomesL = {"lambda = 0.001", "lambda = 0.02", "lambda = 0.2"};

    // (a) perfis de temperatura: Td e T de cada lambda
    vector<vet> Xa(4, x), Ya(4);
    Ya[0] = Td;
    for (int c = 0; c < 3; c++) Ya[c + 1] = res[c].T;
    vector<const char *> nomesA = {"Td", "T (l = 0.001)", "T (l = 0.02)", "T (l = 0.2)"};
    grafico("perfis_temperatura.svg", "Perfis de temperatura", "x [m]", "T [C]", Xa, Ya, nomesA, false, true);

    // (b) potencias
    vector<vet> Xb(3, x), Yb(3);
    for (int c = 0; c < 3; c++) Yb[c] = res[c].Q;
    grafico("potencias.svg", "Potencias otimas", "x [m]", "Qi [W]", Xb, Yb, nomesL, false, false);

    // (c) historico de J
    vector<vet> Xc(3), Yc(3);
    for (int c = 0; c < 3; c++) {
        for (int m = 0; m < (int)res[c].histJ.size(); m++) Xc[c].push_back(m);
        Yc[c] = res[c].histJ;
    }
    grafico("historico_J.svg", "Historico de J", "iteracao", "J(Q)", Xc, Yc, nomesL, true, false);

    return 0;
}

/*
	Nome/Matricula: Lucas Alves da Fonseca/202015821
    Metodo de Bairstow - para achar raizes de polinomio (reais e complexas)

    Esse arquivo tem tres partes:

      PARTE 1 (BAIRSTOW)
      PARTE 2 (EXERCICIO)
	  PARTE 3 (FRACTAL EM IMAGEM)

*/

#include <cmath>
#include <complex>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <vector>
#include <algorithm>
using namespace std;


using Polinomio = vector<double>;
using Complexo = complex<double>;

// PARTE 1 - metodo de Bairstow sozinho

// o grau de um polinomio eh so o tamanho do vetor menos 1
// (mas eu tiro os zeros que sobraram no final, se tiver)

int grau(const Polinomio &p) {
    int n = (int)p.size() - 1;
    while (n > 0 && fabs(p[n]) < 1e-14) {
        n = n - 1;
    }
    return n;
}

// multiplicar dois polinomios: pega cada termo de p, multiplica por cada
// termo de q, e vai somando no lugar certo (isso se chama convolucao)
Polinomio multiplica_polinomios(const Polinomio &p, const Polinomio &q) {
    Polinomio resultado(p.size() + q.size() - 1, 0.0);
    for (size_t i = 0; i < p.size(); i++) {
        for (size_t j = 0; j < q.size(); j++) {
            resultado[i + j] = resultado[i + j] + p[i] * q[j];
        }
    }
    return resultado;
}

// aqui eu monto um polinomio so multiplicando (x - raiz) pra cada raiz
// que eu ja sei. isso so serve pra criar um polinomio de teste, nao tem
// nada a ver com o metodo de Bairstow em si
Polinomio poly_a_partir_das_raizes(const vector<double> &raizes) {
    Polinomio p = {1.0};
    for (double r : raizes) {
        p = multiplica_polinomios(p, {-r, 1.0});
    }
    return p;
}

// o passo principal do metodo: dividir o polinomio "a" por um fator
// quadratico (x^2 - r*x - s). o resultado dessa divisao sao esses
// coeficientes "b"
Polinomio calcula_b(const Polinomio &a, double r, double s) {
    int n = grau(a);
    Polinomio b(n + 1, 0.0);
    b[n] = a[n];
    if (n >= 1) {
        b[n - 1] = a[n - 1] + r * b[n];
    }
    for (int i = n - 2; i >= 0; i--) {
        b[i] = a[i] + r * b[i + 1] + s * b[i + 2];
    }
    return b;
}

// a mesma ideia de cima, mas aplicada em cima do "b" pra achar as
// derivadas que a gente precisa pro Newton-Raphson (passo seguinte)
Polinomio calcula_c(const Polinomio &b, double r, double s) {
    int n = grau(b);
    Polinomio c(n + 1, 0.0);
    c[n] = b[n];
    if (n >= 1) {
        c[n - 1] = b[n - 1] + r * c[n];
    }
    for (int i = n - 2; i >= 1; i--) {
        c[i] = b[i] + r * c[i + 1] + s * c[i + 2];
    }
    return c;
}

// essa struct so devolve varias coisas de uma vez (r, s, quantas
// iteracoes gastou e se convergiu ou nao)
struct ResultadoRS {
    double r;
    double s;
    int iteracoes;
    bool convergiu;
};

// aqui a gente vai "chutando" valores de r e s e corrigindo eles aos poucos
// (tipo o metodo de Newton-Raphson, so que com 2 variaveis) ate o resto da
// divisao ficar bem pertinho de zero
ResultadoRS acha_r_e_s(const Polinomio &a, double r0, double s0,
                        double tolerancia = 1e-8, int max_iteracoes = 200) {
    double r = r0;
    double s = s0;

    for (int iteracao = 1; iteracao <= max_iteracoes; iteracao++) {
        Polinomio b = calcula_b(a, r, s);
        double b0 = b[0];
        double b1 = b[1];

        Polinomio c = calcula_c(b, r, s);
        double c1 = c[1];
        double c2 = c[2];
        double c3 = c[3];

        // isso aqui eh so resolver um sistema de 2 equacoes e 2 incognitas
        // (regra de Cramer, que a gente ja viu em algebra linear)
        double determinante = c1 * c3 - c2 * c2;

        if (fabs(determinante) < 1e-14) {
            // se o determinante ficar quase zero, o sistema nao da pra
            // resolver direito. entao eu so mudo um pouco o chute e sigo
            r = r + 1.0;
            s = s + 1.0;
            continue;
        }

        double delta_r = (-b0 * c3 - (-b1) * c2) / determinante;
        double delta_s = (c1 * (-b1) - c2 * (-b0)) / determinante;

        r = r + delta_r;
        s = s + delta_s;

        // se o r ou s "explodirem" pra um numero absurdo, para logo e
        // marca como divergiu (evita ficar rodando ate max_iteracoes atoa)
        if (!isfinite(r) || !isfinite(s) || fabs(r) > 1e8 || fabs(s) > 1e8) {
            return {r, s, iteracao, false};
        }

        double erro_r;
        if (r != 0.0) {
            erro_r = fabs(delta_r / r);
        } else {
            erro_r = fabs(delta_r);
        }

        double erro_s;
        if (s != 0.0) {
            erro_s = fabs(delta_s / s);
        } else {
            erro_s = fabs(delta_s);
        }

        if (erro_r < tolerancia && erro_s < tolerancia) {
            return {r, s, iteracao, true};  // convergiu!
        }
    }

    // se chegou aqui, estourou o numero maximo de iteracoes sem convergir
    return {r, s, max_iteracoes, false};
}

// Essa eh a funcao principal. Passa o polinomio "a" (vetor de coeficientes)
// e ela devolve todas as raizes (reais e complexas).
//
// Exemplo de uso:
// vector<Complexo> raizes = bairstow({2, 3, 5});  // 2 + 3x + 5x^2
vector<Complexo> bairstow(Polinomio a, double r0 = 1.0, double s0 = 1.0,
                                double tolerancia = 1e-8, int max_iteracoes = 200) {
    vector<Complexo> raizes;
    Polinomio polinomio_atual = a;  // faco uma copia pra nao estragar o original

    // enquanto o polinomio ainda tiver grau maior que 2, vou tirando as
    // raizes de 2 em 2 (por isso o metodo sempre acha as raizes em pares)
    while (grau(polinomio_atual) > 2) {
        ResultadoRS resultado = acha_r_e_s(polinomio_atual, r0, s0, tolerancia, max_iteracoes);

        if (!resultado.convergiu) {
            // se nao convergiu, tenta de novo com um chute padrao
            resultado = acha_r_e_s(polinomio_atual, 1.0, 1.0, tolerancia, max_iteracoes);
        }

        double r = resultado.r;
        double s = resultado.s;

        // agora que achei r e s, uso a formula de Bhaskara pra tirar as
        // duas raizes do fator quadratico x^2 - r*x - s = 0
        Complexo delta = r * r + 4.0 * s;
        Complexo raiz1 = (r + sqrt(delta)) / 2.0;
        Complexo raiz2 = (r - sqrt(delta)) / 2.0;
        raizes.push_back(raiz1);
        raizes.push_back(raiz2);

        // "deflaciona" o polinomio, ou seja, divide ele pelo fator que achei
        // pra sobrar um polinomio menor (2 graus a menos) e continuar
        int n = grau(polinomio_atual);
        Polinomio b = calcula_b(polinomio_atual, r, s);
        polinomio_atual = Polinomio(b.begin() + 2, b.begin() + n + 1);
    }

    // no final sobra um polinomio de grau 1 ou 2, que da pra resolver direto
    int n = grau(polinomio_atual);

    if (n == 2) {
        double a0 = polinomio_atual[0];
        double a1 = polinomio_atual[1];
        double a2 = polinomio_atual[2];
        Complexo delta = a1 * a1 - 4 * a2 * a0;
        raizes.push_back((-a1 + sqrt(delta)) / (2.0 * a2));
        raizes.push_back((-a1 - sqrt(delta)) / (2.0 * a2));
    } else if (n == 1) {
        double a0 = polinomio_atual[0];
        double a1 = polinomio_atual[1];
        raizes.push_back(Complexo(-a0 / a1, 0.0));
    }

    return raizes;
}

// Fim da parte 1


// PARTE 2 - aplicando no exercicio

void imprime_raizes(vector<Complexo> raizes) {
    sort(raizes.begin(), raizes.end(),
              [](const Complexo &x, const Complexo &y) { return x.real() < y.real(); });

    for (const auto &z : raizes) {
        if (fabs(z.imag()) < 1e-6) {
            printf("  x = %.6f\n", z.real());
        } else {
            printf("  x = %.6f %+.6fi\n", z.real(), z.imag());
        }
    }
}

void teste_com_raizes_conhecidas() {
    cout << "Polinomio com raizes que eu ja sei quais sao \n";

    // eu escolhi essas raizes de proposito, so pra conferir se o programa
    // acerta elas de volta
    vector<double> raizes_que_eu_sei = {-3, -2, -1, 0.5, 1, 2, 4};
    Polinomio polinomio = poly_a_partir_das_raizes(raizes_que_eu_sei);

    cout << "polinomio gerado: ";
    for (double c : polinomio) printf("%.2f ", c);
    cout << "\n";

    vector<Complexo> raizes_encontradas = bairstow(polinomio, 0.5, 0.5);
    cout << "raizes que o programa achou:\n";
    imprime_raizes(raizes_encontradas);
    cout << "\n";
}

void teste_com_chutes_diferentes() {
    cout << "Mudando o chute inicial (r0, s0) \n";

    Polinomio polinomio = poly_a_partir_das_raizes({-3, -2, -1, 0.5, 1, 2, 4});

    // aqui eu so testo varios chutes iniciais diferentes pra ver quantas
    // iteracoes cada um precisa (e se algum nao converge)
    vector<pair<double, double>> chutes = {
        {0, 0}, {0.5, 0.5}, {1, 1}, {-1, 2}, {5, -5}, {10, 10}};

    for (auto par : chutes) {
        double r0 = par.first;
        double s0 = par.second;
        ResultadoRS resultado = acha_r_e_s(polinomio, r0, s0);
        printf("chute (%.2f, %.2f) -> %d iteracoes, convergiu = %s\n",
               r0, s0, resultado.iteracoes, resultado.convergiu ? "sim" : "nao");
    }
    cout << "\n";
}

// esse polinomio vem do sistema massa-mola-amortecedor com 2 graus de
// liberdade que o professor pediu na atividade. eh o determinante da
// matriz M*lambda^2 + C*lambda + K (cada posicao da matriz eh um
// polinomio de grau 2 em lambda, ai eu multiplico e subtraio na mao)
Polinomio monta_polinomio_do_sistema_massa_mola(double m1, double m2,
                                                 double c1, double c2, double c3,
                                                 double k1, double k2, double k3) {
    double M[2][2] = {{m1, 0}, {0, m2}};
    double C[2][2] = {{c1 + c2, -c2}, {-c2, c2 + c3}};
    double K[2][2] = {{k1 + k2, -k2}, {-k2, k2 + k3}};

    auto posicao = [&](int i, int j) -> Polinomio {
        return {K[i][j], C[i][j], M[i][j]};  // termos lambda^0, ^1, ^2
    };

    Polinomio a11 = posicao(0, 0);
    Polinomio a12 = posicao(0, 1);
    Polinomio a21 = posicao(1, 0);
    Polinomio a22 = posicao(1, 1);

    Polinomio produto1 = multiplica_polinomios(a11, a22);
    Polinomio produto2 = multiplica_polinomios(a12, a21);

    // subtrair polinomio eh so subtrair termo a termo
    Polinomio determinante(produto1.size());
    for (size_t i = 0; i < produto1.size(); i++) {
        determinante[i] = produto1[i] - produto2[i];
    }

    return determinante;
}

void teste_sistema_massa_mola() {
    cout << "Aplicando no sistema massa-mola-amortecedor (APC2) \n";

    // valores que eu escolhi pro exemplo (poderia ser qualquer outro valor)
    double m1 = 2.0, m2 = 1.0;
    double k1 = 300.0, k2 = 200.0, k3 = 100.0;
    double c1 = 4.0, c2 = 3.0, c3 = 2.0;

    Polinomio polinomio = monta_polinomio_do_sistema_massa_mola(m1, m2, c1, c2, c3, k1, k2, k3);
    cout << "polinomio caracteristico: ";
    for (double c : polinomio) printf("%.2f ", c);
    cout << "\n";

    vector<Complexo> autovalores = bairstow(polinomio, -1.0, -1.0);
    cout << "autovalores encontrados:\n";
    imprime_raizes(autovalores);

    cout << "\ncomo a parte real de todo mundo deu negativa, o sistema eh\n";
    cout << "estavel (as oscilacoes vao diminuindo com o tempo, por causa\n";
    cout << "do amortecimento)\n\n";
}

// aqui eu testo varios chutes iniciais (r0, s0) numa grade e guardo quantas
// iteracoes cada um precisou, salvo num .csv (pra abrir em algum programa para criar imagem se
// quiser), a Parte 3 faz esse csv como uma imagem de um fractal em bpm.
void gera_fractal_de_bairstow(const Polinomio &polinomio,
                               double r_min, double r_max,
                               double s_min, double s_max,
                               int pontos, int max_iteracoes,
                               string nome_do_arquivo) {
    ofstream arquivo(nome_do_arquivo);
    arquivo << "r0,s0,iteracoes\n";

    for (int i = 0; i < pontos; i++) {
        double s0 = s_min + i * (s_max - s_min) / (pontos - 1);
        for (int j = 0; j < pontos; j++) {
            double r0 = r_min + j * (r_max - r_min) / (pontos - 1);
            ResultadoRS resultado = acha_r_e_s(polinomio, r0, s0, 1e-6, max_iteracoes);
            int valor;
            if (resultado.convergiu) {
                valor = resultado.iteracoes;
            } else {
                valor = max_iteracoes;
            }
            arquivo << r0 << "," << s0 << "," << valor << "\n";
        }
    }

    arquivo.close();
    cout << "fractal (dados) salvo em: " << nome_do_arquivo << "\n";
}


// PARTE 3 - criar uma imagem de fractal em bmp 

void iteracoes_vira_cor(int iteracoes, int max_iteracoes,
                         unsigned char &r, unsigned char &g, unsigned char &b) {
    if (iteracoes >= max_iteracoes) {
        r = 0; g = 0; b = 0;  // preto = nao convergiu / divergiu
        return;
    }
    // quanto MENOS iteracoes precisou (convergencia rapida), mais claro
    // fica; quanto mais iteracoes, mais escuro/azul
    double t = (double)iteracoes / max_iteracoes;
    r = (unsigned char)(255 * (1.0 - t));
    g = (unsigned char)(255 * (1.0 - t) * (1.0 - t));
    b = (unsigned char)(255 * t + 40);
}

// funcoes auxiliares so pra escrever numeros de 2 e 4 bytes no arquivo
// (formato BMP exige "little endian", ou seja, byte menos significativo
// primeiro por isso escrevo byte a byte em vez de jogar o int direto)
void escreve_u16(ofstream &arquivo, unsigned short valor) {
    unsigned char bytes[2] = {(unsigned char)(valor & 0xFF),
                              (unsigned char)((valor >> 8) & 0xFF)};
    arquivo.write((char *)bytes, 2);
}
void escreve_u32(ofstream &arquivo, unsigned int valor) {
    unsigned char bytes[4] = {(unsigned char)(valor & 0xFF),
                              (unsigned char)((valor >> 8) & 0xFF),
                              (unsigned char)((valor >> 16) & 0xFF),
                              (unsigned char)((valor >> 24) & 0xFF)};
    arquivo.write((char *)bytes, 4);
}

// essa e a versao "gera_fractal_de_bairstow" so que ao inves de escrever
// num csv, ela escreve os pixels direto num arquivo .bmp (imagem nativa
// do Windows)
void gera_fractal_de_bairstow_imagem(const Polinomio &polinomio,
                                      double r_min, double r_max,
                                      double s_min, double s_max,
                                      int pontos, int max_iteracoes,
                                      string nome_do_arquivo) {
    int largura = pontos;
    int altura = pontos;

    // cada linha do BMP precisa ter um numero de bytes multiplo de 4
    // (isso se chama "padding"); como cada pixel usa 3 bytes (B,G,R),
    // calculo quantos bytes de enchimento faltam no final de cada linha
    int bytes_por_linha_sem_padding = largura * 3;
    int padding = (4 - (bytes_por_linha_sem_padding % 4)) % 4;
    int bytes_por_linha = bytes_por_linha_sem_padding + padding;

    int tamanho_dados_pixels = bytes_por_linha * altura;
    int tamanho_cabecalhos = 14 + 40;  // 14 = file header, 40 = info header
    int tamanho_total_arquivo = tamanho_cabecalhos + tamanho_dados_pixels;

    ofstream arquivo(nome_do_arquivo,ios::binary);

    // 	BITMAPFILEHEADER (14 bytes)
    arquivo.write("BM", 2);                       // assinatura do formato BMP
    escreve_u32(arquivo, tamanho_total_arquivo);   // tamanho do arquivo inteiro
    escreve_u32(arquivo, 0);                       // reservado (nao usa)
    escreve_u32(arquivo, tamanho_cabecalhos);      // onde comecam os pixels

    // 	BITMAPINFOHEADER (40 bytes)
    escreve_u32(arquivo, 40);              // tamanho desse cabecalho
    escreve_u32(arquivo, largura);
    escreve_u32(arquivo, altura);
    escreve_u16(arquivo, 1);               // numero de planos (sempre 1)
    escreve_u16(arquivo, 24);              // bits por pixel (24 = R,G,B sem transparencia)
    escreve_u32(arquivo, 0);               // sem compressao
    escreve_u32(arquivo, tamanho_dados_pixels);
    escreve_u32(arquivo, 2835);            // resolucao horizontal (pixels/metro) -- so cosmetico
    escreve_u32(arquivo, 2835);            // resolucao vertical -- so cosmetico
    escreve_u32(arquivo, 0);               // paleta de cores (0 = nao usa)
    escreve_u32(arquivo, 0);               // cores "importantes" (0 = todas)

    // 			 		dados dos pixels 
    // BMP guarda as linhas de BAIXO pra CIMA (a primeira linha escrita
    // no arquivo e a de baixo da imagem), e cada pixel na ordem B,G,R
    // (invertido, nao R,G,B)
    int divergiu = 0;
    for (int i = altura - 1; i >= 0; i--) {
        double s0 = s_min + i * (s_max - s_min) / (altura - 1);
        for (int j = 0; j < largura; j++) {
            double r0 = r_min + j * (r_max - r_min) / (largura - 1);

            ResultadoRS resultado = acha_r_e_s(polinomio, r0, s0, 1e-6, max_iteracoes);

            int valor_iteracoes;
            if (resultado.convergiu) {
                valor_iteracoes = resultado.iteracoes;
            } else {
                valor_iteracoes = max_iteracoes;
                divergiu++;
            }

            unsigned char r, g, b;
            iteracoes_vira_cor(valor_iteracoes, max_iteracoes, r, g, b);

            // ordem B,G,R (BMP e "ao contrario")
            arquivo.write((char *)&b, 1);
            arquivo.write((char *)&g, 1);
            arquivo.write((char *)&r, 1);
        }
        // completa o "padding" no final da linha, se precisar
        unsigned char zero = 0;
        for (int p = 0; p < padding; p++) arquivo.write((char *)&zero, 1);
    }

    arquivo.close();
    printf("fractal (imagem .bmp) salvo em: %s  (%d de %d pontos divergiram)\n",
           nome_do_arquivo.c_str(), divergiu, largura * altura);
}


int main() {
    teste_com_raizes_conhecidas();
    teste_com_chutes_diferentes();
    teste_sistema_massa_mola();

    cout << "Gerando o fractal de Bairstow (em .csv) \n";

    Polinomio polinomio_exemplo = {-1, 0, 0, 0, 0, 1};  // isso aqui e x^5 - 1
    gera_fractal_de_bairstow(polinomio_exemplo, -3, 3, -3, 3, 100, 60,
                              "fractal_x5_menos_1.csv");

    Polinomio polinomio_sistema = monta_polinomio_do_sistema_massa_mola(
        2.0, 1.0, 4.0, 3.0, 2.0, 300.0, 200.0, 100.0);
    gera_fractal_de_bairstow(polinomio_sistema, -30, 30, -300, 300, 100, 60,
                              "fractal_sistema_2gdl.csv");

    cout << "\nGerando a imagem do fractal de Bairstow em bmp\n";

    gera_fractal_de_bairstow_imagem(polinomio_exemplo, -3, 3, -3, 3, 600, 60,
                                     "fractal_x5_menos_1.bmp");

    gera_fractal_de_bairstow_imagem(polinomio_sistema, -30, 30, -300, 300, 600, 60,
                                     "fractal_sistema_2gdl.bmp");

    return 0;
}
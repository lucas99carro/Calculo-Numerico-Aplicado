/*
Nome: Lucas Alves da Fonseca
Matrícula: 202015821




5) a) Porque o 100 ºC e 20 ºC são condições de contorno do sistema, ou seja são parametros constanste, 
	sendo só as temperaturas internas incógnitas possíveis de serem calculadas por Gauss-Seidel.
	
   b) A difença está na parte de fazer as equações usando a linha da matriz, por exemplo em X1(j+1)= 
   (b1- a12*X2(j) - a13*X3(j))/a11 para Jacobi você não substitui esse novo X1 na equação de X2(j+1)
   ficando igual à (b2 - a21*X1(j) - a23*X3(j))/a22) em Gauss-Seidel esse X1(j+1) já iria para a equação
   de X2(j+1) e não seria depois de calculados todos como é no Jacobi.
   

   c) Com mais nós, a informação das bordas leva mais varreduras para se propagar até o interior, e a convergência 
   fica mais lenta. Nos resultados conseguidos a partir do código em n = 5 precisa de 56 iterações,n = 10 de 178 
   (cerca de 3,2 vezes mais) e n = 20 de 598 (cerca de 3,4 vezes mais que n = 10). Ou seja, ao dobrar a malha as 
   iterações ficam mais de 3 vezes maiores, tendendo a crescer com n². E vendo por "ns" aleatórios fica ainda mais 
   nítido que quanto mais refinada a malha cresce bastante o numero de iterações, por exemplo em n = 100 as 
   iterações já vão para 10.676 então tem um aumento expressivo quanto mais vai refinando a malha.



*/

#include <iostream>
#include <vector>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <string>
#include <sstream>
using namespace std;


typedef vector<vector<double> > Matriz;


const double TOL = 1e-6;
const int MAX_ITER = 100000;



// Cria a matriz com 20 °C nas bordas e a borda inferior a 100 °C

Matriz inicializar(int n) {
	Matriz T(n + 2, vector<double>(n + 2, 20.0));
	for (int i = 1; i <= n; i++){
		T[i][0] = 100.0;
	}

	return T;
}




// Faz as varreduras de Gauss-Seidel. Retorna o número de iterações

int GaussSiedel(Matriz &T, int n, double &erro) {
	int iter = 0;
	erro = 1e30;
	while (erro > TOL && iter < MAX_ITER) {
		erro = 0.0;
		for (int j = 1; j <= n; j++) {
			for (int i = 1; i <= n; i++) {
				double antigo = T[i][j];
				T[i][j] = (T[i - 1][j] + T[i + 1][j] +
				T[i][j - 1] + T[i][j + 1]) / 4.0;
				double diferenca = fabs(T[i][j] - antigo);
				if (diferenca > erro){
					erro = diferenca;
				}
			}
		}
		iter++;
	}
	return iter;
}

// Maior resíduo |4T - soma dos vizinhos| entre os nós internos

double residuoMaximo(const Matriz &T, int n) {
	double maior = 0.0;
	for (int j = 1; j <= n; j++) {
		for (int i = 1; i <= n; i++) {
			double r = 4.0 * T[i][j] - (T[i - 1][j] + T[i + 1][j] +
			T[i][j - 1] + T[i][j + 1]);
			if (fabs(r) > maior){
				maior = fabs(r);
			}
		}
	}
	return maior;
}


// Salva a matriz (incluindo bordas) em arquivo.
void salvarArquivo(const Matriz &T, int n, const string &nomeArquivo) {
	ofstream arq(nomeArquivo.c_str());
	arq << fixed << setprecision(4);
	for (int j = n + 1; j >= 0; j--) {
		for (int i = 0; i <= n + 1; i++){
		
			arq << setw(10) << T[i][j];
		}
		arq << "\n";
	}
}



// Roda a simulação completa para um valor de n

int simular(int n) {
	Matriz T = inicializar(n);
	double erro;
	int iter = GaussSiedel(T, n, erro);
	stringstream nome;
	nome << "temperaturas_n" << n << ".dat";
	salvarArquivo(T, n, nome.str());
	int centro = (n + 1) / 2; // nó central
	cout << "=== n = " << n << " ===" << endl;
	cout << "Convergiu: " << (erro < TOL ? "sim" : "nao") << endl;
	cout << "Iteracoes: " << iter << endl;
	cout << scientific << setprecision(3);
	cout << "Erro final: " << erro << endl;
	cout << "Residuo maximo: " << residuoMaximo(T, n) << endl;
	cout << fixed << setprecision(4);
	cout << "Temperatura do no central T(" << centro + 1 << "," << centro + 1
	<< ") = " << T[centro][centro] << " C" << endl;
	cout << "Matriz salva em " << nome.str() << endl << endl;
	return iter;
}


int main() {
	int it5 = simular(5);
	int it10 = simular(10);
	int it20 = simular(20);
	
	int a = 0.0;
	cout << "Um n qualquer: ";
	cin >> a;
	
	
	
	int itQuQer = simular(a);
	cout << "Comparacao do numero de iteracoes:" << endl;
	cout << "n = 5 : " << it5 << endl;
	cout << "n = 10 : " << it10 << endl;
	cout << "n = 20 : " << it20 << endl;
	cout << "n = "<< a << " : " << itQuQer << endl;
	return 0;
}

#include<iostream>
#include<vector>
#include<complex>
#include<cmath>
#include<chrono>
double normaVec(const std::vector<std::complex<double>>& psi){

    double suma = 0.0;

    for (std::size_t s = 0; s < psi.size(); s++){
        suma += std::norm(psi[s]);
    }

    return std::sqrt(suma);
}

double error(const std::vector<std::complex<double>>& a,
             const std::vector<std::complex<double>>& b){

    double suma = 0.0;

    for (std::size_t s = 0; s < a.size(); s++){
        suma += std::norm(a[s] - b[s]);
    }

    return std::sqrt(suma);
}


int pauli_z(int s, int i){
    return 1 - 2 * ((s >> i) & 1);
    }


double seconds(){

    return std::chrono::duration<double>(
        std::chrono::steady_clock::now().time_since_epoch()
    ).count();
}

int pauli_x(int s, int i){
    return s ^ (1 << i);
    }


std::vector<std::complex<double>> aplicar_HIsing(const std::vector <std::complex<double>>& psi,int n,double j,double g){
    std::vector<std::complex<double>> phi(std::pow(2,n));
    for(int s = 0; s < phi.size(); s++){
        std::complex <double> campo = 0;
        double interaccion = 0;
        for(int i = 0; i < n; i++){
            int s_new = pauli_x(s,i);
            campo += psi[s_new];
            interaccion += pauli_z(s,i) * pauli_z(s, (i+1)%n);
            }
        phi[s] = -j * interaccion * psi[s] - g * campo;
        }
    return phi;
    }


std::vector<std::complex<double>> chebyshevState_Ising(const std::vector<std::complex<double>>& propagadorActual, const std::vector<std::complex<double>>& propagadorAnterior, int n, double j, double g){
    std::vector<std::complex<double>> propagador(propagadorActual.size());
    propagador = aplicar_HIsing(propagadorActual, n, j, g);
    for(int s = 0; s < propagador.size(); s++){
        propagador[s] = 2.0 * propagador[s] - propagadorAnterior[s];
        }
    return propagador; 
    }


std::complex<double>coefBessel(int k, double x){
    if (k==0){
        return std::cyl_bessel_j(k,x);
        }
    std::complex<double> z(0.0, -1.0);   
    return 2.0 * std::pow(z, k) * std::cyl_bessel_j(k,x);    
    }


std::vector<std::complex<double>> exp(int m, const std::vector<std::complex<double>>& psi0, int n, double j, double g, double t){
    double norm = n * (std::abs(j) + std::abs(g));
    std::vector<std::complex<double>> propagador0 = psi0;
    double jScaled = j/norm;
    double gScaled = g/norm;
    std::vector<std::complex<double>> propagador1 = aplicar_HIsing(psi0, n, jScaled, gScaled);
    std::vector<std::complex<double>> psi = propagador0;
    std::complex<double> c0 = coefBessel(0, t * norm);

    for (int s = 0; s < psi.size(); s++){
        psi[s] *= c0;
    }     
    std::complex<double> c1 = coefBessel(1, t * norm);
    for (int s = 0; s < psi.size(); s++){     
        psi[s] += c1 * propagador1[s];
    }
    for(int k = 2; k< m; k++){
        std::vector<std::complex<double>> propagador = chebyshevState_Ising(propagador1, propagador0, n, jScaled, gScaled);   
        std::complex<double> ck = coefBessel(k, t * norm);
        for (int s = 0; s < psi.size(); s++){
            psi[s] += ck * propagador[s];
        }
        propagador0 = propagador1;
        propagador1 = propagador;
        }
    return psi;
    }


int main(){
    int n = 10;
    int m = 80;

    double j = 1.0;
    double t = 0.5;

    std::size_t dim = 1ULL << n;

    std::vector<std::complex<double>> psi0(dim);

    psi0[0] = 1.0;

    double campos[] = {1.0, 0.5, 1.5};

    for (double g : campos){

        double inicio = seconds();

        std::vector<std::complex<double>> psi =
            exp(m, psi0, n, j, g, t);

        double final = seconds();

        std::cout << "\nResultado con g = "
                  << g << "\n";

        std::cout << "[ ";

        for (std::size_t s = 0; s < psi.size(); s++){
            std::cout << psi[s] << " ";
        }

        std::cout << "]\n";

        std::cout << "Norma: "
                  << normaVec(psi) << "\n";

        std::cout << "Error de norma: "
                  << std::abs(normaVec(psi) - 1.0)
                  << "\n";

        std::cout << "Tiempo de ejecucion: "
                  << final - inicio
                  << " segundos\n";
    }

    return 0;
    }

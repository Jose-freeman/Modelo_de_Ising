#include <iostream>
#include <vector>
#include "complex.hpp"
#include "Matriz.hpp"

std::vector<complex> RK4(const Matriz &H, const std::vector<complex> &psi, double h) {
    complex menos_i(0.0, -1.0);

    std::vector<complex> rk1 = menos_i * (H * psi);
    std::vector<complex> rk2 = menos_i * (H * (psi + (h / 2.0) * rk1));
    std::vector<complex> rk3 = menos_i * (H * (psi + (h / 2.0) * rk2));
    std::vector<complex> rk4 = menos_i * (H * (psi + h * rk3));

    return psi + (h / 6.0) * (rk1 + 2.0 * rk2 + 2.0 * rk3 + rk4);
}

Matriz calculo_Hamiltoniano(int N, double J, double g) {
    Matriz E(2, 2);
    E(0, 0) = complex(1.0, 0.0);
    E(1, 1) = complex(1.0, 0.0);

    Matriz X(2, 2);
    X(0, 1) = complex(1.0, 0.0);
    X(1, 0) = complex(1.0, 0.0);

    Matriz Z(2, 2);
    Z(0, 0) = complex(1.0, 0.0);
    Z(1, 1) = complex(-1.0, 0.0);

    size_t dim = 1ULL << N;

    Matriz Hamilton_z(dim, dim);
    for (int i = 0; i < N - 1; ++i) {
        Matriz matriz_z;
        for (int j = 0; j < N; ++j) {
            if (i == 0 && j == 0) {
                matriz_z = Z;
            }
            if (i != 0 && j == 0) {
                matriz_z = E;
            }
            if ((j == i || j == i + 1) && j != 0) {
                matriz_z = matriz_z.kron(Z);
            }
            if ((j != i && j != i + 1) && j != 0) {
                matriz_z = matriz_z.kron(E);
            }
        }
        Hamilton_z = Hamilton_z + matriz_z;
    }

    Matriz Hamilton_x(dim, dim);
    for (int i = 0; i < N; ++i) {
        Matriz matriz_x;
        for (int j = 0; j < N; ++j) {
            if (i == 0 && j == 0) {
                matriz_x = X;
            }
            if (i != 0 && j == 0) {
                matriz_x = E;
            }
            if (j == i && j != 0) {
                matriz_x = matriz_x.kron(X);
            }
            if (j != i && j != 0) {
                matriz_x = matriz_x.kron(E);
            }
        }
        Hamilton_x = Hamilton_x + matriz_x;
    }

    Matriz H(dim, dim);
    H = H - ((Hamilton_z * J) + (Hamilton_x * g));
    return H;
}

void imprimir_psi(const std::vector<complex> &psi) {
    std::cout << "[ ";
    for (size_t i = 0; i < psi.size(); ++i) {
        std::cout << "(" << psi[i].getReal() << " + " << psi[i].getImag() << "i) ";
    }
    std::cout << "]" << std::endl;
}

int main() {
    double J = 1.0;
    double g = 1.0;
    int N = 5;
    int time = 100;
    double tamano_paso = 0.1;
    int posicion_1_en_psi = 0;

    size_t dim = 1ULL << N;
    std::vector<complex> psi(dim, complex(0.0, 0.0));
    psi[posicion_1_en_psi] = complex(1.0, 0.0);

    Matriz H = calculo_Hamiltoniano(N, J, g);
    for (int i = 0; i < time; ++i) {
        psi = RK4(H, psi, tamano_paso);
    }
    std::cout << "psi y norma con g = 1.0" << std::endl;
    imprimir_psi(psi);
    std::cout << normaVec(psi) << std::endl << std::endl;

    size_t dim = 1ULL << N;
    std::vector<complex> psi(dim, complex(0.0, 0.0));
    psi[posicion_1_en_psi] = complex(1.0, 0.0);
    g = 0.5;
    H = calculo_Hamiltoniano(N, J, g);
    for (int i = 0; i < time; ++i) {
        psi = RK4(H, psi, tamano_paso);
    }
    std::cout << "psi y norma con g = 0.5" << std::endl;
    imprimir_psi(psi);
    std::cout << normaVec(psi) << std::endl << std::endl;
    
    size_t dim = 1ULL << N;
    std::vector<complex> psi(dim, complex(0.0, 0.0));
    psi[posicion_1_en_psi] = complex(1.0, 0.0);
    g = 1.5;
    H = calculo_Hamiltoniano(N, J, g);
    for (int i = 0; i < time; ++i) {
        psi = RK4(H, psi, tamano_paso);
    }
    std::cout << "psi y norma con g = 1.5" << std::endl;
    imprimir_psi(psi);
    std::cout << normaVec(psi) << std::endl;

    return 0;
}


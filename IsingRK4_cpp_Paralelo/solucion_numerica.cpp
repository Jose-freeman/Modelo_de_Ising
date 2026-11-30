#include "Matriz.hpp"
#include "complex.hpp"
#include <fstream>
#include <iomanip>
#include <iostream>
#include <mpi.h>
#include <sys/time.h>
#include <vector>

double seconds() {
  struct timeval tmp;
  double sec;
  gettimeofday(&tmp, (struct timezone *)0);
  sec = tmp.tv_sec + ((double)tmp.tv_usec) / 1000000.0;

  return sec;
}
std::vector<complex> RK4(const Matriz &H, const std::vector<complex> &psi,
                         double h) {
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

int main(int argc, char **argv) {

  MPI_Init(&argc, &argv);

  int rank;
  int size;

  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  MPI_Comm_size(MPI_COMM_WORLD, &size);

  double J = 1.0;
  int N = 10;
  int time = 100;
  double tamano_paso = 0.005;
  int posicion_1_en_psi = 0;
  double valores_g[4] = {0.5, 1.0, 1.5, 2.0};

  if (size != 4) {
    if (rank == 0) {
      std::cout << "Se requieren 4 procesos" << std::endl;
    }
    MPI_Finalize();
    return 0;
  }

  double g = valores_g[rank];

  size_t dim = 1ULL << N;
  std::vector<complex> psi(dim, complex(0.0, 0.0));
  psi[posicion_1_en_psi] = complex(1.0, 0.0);

  double time_run_1 = seconds();

  Matriz H = calculo_Hamiltoniano(N, J, g);
  for (int i = 0; i < time; ++i) {
    psi = RK4(H, psi, tamano_paso);
  }
  double time_run_2 = seconds();
  if (rank == 0) {
    double time = time_run_2 - time_run_1;
    std::ofstream archivo("resultados.dat", std::ios::app);
    archivo << "1" << " " << time << "\n";

    archivo.close();
  }
  std::cout << "psi y norma con g = " << g << std::endl;
  imprimir_psi(psi);
  std::cout << normaVec(psi) << std::endl << std::endl;
  std::cout << "Tiempo para run (g = " << g << " ) " << time_run_2 - time_run_1
            << std::endl;

  MPI_Finalize();
  return 0;
}

#!/usr/bin/env python3
import numpy as np

def RK4(H, psi, h):
    rk1 = -1j * (H @ psi)
    rk2 = -1j * (H @ (psi + h/2 * rk1))
    rk3 = -1j * (H @ (psi + h/2 * rk2))
    rk4 = -1j * (H @ (psi + h * rk3))
    return psi + h/6 * (rk1 + 2 * rk2 + 2 * rk3 + rk4)

def calculo_Hamiltoniano(N, J, g):
    E = np.array([[1, 0], [0, 1]])
    X = np.array([[0, 1],[1, 0]])
    Z = np.array([[1, 0], [0, -1]])

    Hamilton_z = np.zeros((2**N, 2**N), dtype=complex)
    for i in range(N-1):
        for j in range(N):

            if i == 0 and j == 0:
                matriz_z = Z
            if i != 0 and j == 0:
                matriz_z = E

            if (j == i or j == i + 1) and j != 0:
                matriz_z = np.kron(matriz_z, Z)
            if (j != i and j != i + 1) and j != 0:
                matriz_z = np.kron(matriz_z, E)

        Hamilton_z += matriz_z

    Hamilton_x = np.zeros((2**N, 2**N), dtype=complex)
    for i in range(N):
        for j in range(N):

            if i == 0 and j == 0:
                matriz_x = X
            if i != 0 and j == 0:
                matriz_x = E

            if j == i and j != 0:
                matriz_x = np.kron(matriz_x, X)
            if j != i and j != 0:
                matriz_x = np.kron(matriz_x, E)

        Hamilton_x += matriz_x
    H = np.zeros((2**N, 2**N), dtype=complex)
    H -= J * Hamilton_z + g * Hamilton_x
    return H

def main():
    J = 1.0
    g = 1.0
    N = 5
    time = 100
    tamaño_paso = 0.1
    posisicion_1_en_psi = 0

    psi = np.zeros(2**N, dtype=complex)
    psi[posisicion_1_en_psi] = 1

    H = calculo_Hamiltoniano(N,J,g)

    for i in range(time):
        psi = RK4(H, psi, tamaño_paso)

     print("psi y norma con g = 1.0")
    print(psi)
    print(np.linalg.norm(psi))

    psi = np.zeros(2**N, dtype=complex)
    g = 0.5
    H = calculo_Hamiltoniano(N,J,g)

    for i in range(time):
        psi = RK4(H, psi, tamaño_paso)

    print("psi y norma con g = 0.5")
    print(psi, )
    print(np.linalg.norm(psi))

    psi = np.zeros(2**N, dtype=complex)
    g = 1.5
    H = calculo_Hamiltoniano(N,J,g)

    for i in range(time):
        psi = RK4(H, psi, tamaño_paso)

    print("psi y norma con g = 1.5")
    print(psi)
    print(np.linalg.norm(psi))


main()

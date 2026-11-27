#!/usr/bin/env python3
import numpy as np
import numpy.typing as npt

def RK4(H: npt.NDArray[np.float128], psi: npt.NDArray[np.complex128], h: float) -> npt.NDArray[np.complex128]:
    """
    Implementa el método clásico de Runge-Kutta de cuarto orden (RK4)
    para resolver la ecuación de Schrödinger.

    Parameters
    ----------
    H : np.ndarray
        Matriz hamiltoniana del sistema.
    psi : np.ndarray
        Vector de estado del sistema en el instante actual.
    h : float
        Paso temporal.

    Returns
    -------
    np.ndarray
        Vector de estado psi en el siguiente instante de tiempo.
    """
    # Estas son las constantes propias del método
    k1 = -1j * h * (H @ psi)
    k2 = -1j * h * (H @ (psi + k1 / 2))
    k3 = -1j * h * (H @ (psi + k2 / 2))
    k4 = -1j * h * (H @ (psi + k3))

    # Estado psi en el siguiente instante de tiempo
    return psi + (k1 + 2*k2 + 2*k3 + k4) / 6

def calculo_Hamiltoniano(N: int, J: float, g: float) -> npt.NDArray[np.float128]:
    """
    Calcula el hamiltoniano del sistema donde N representa la cantidad de spines. J y g son constantes. Esta matriz es de tamaño 2^N por 2^N.
    
    Parameters
    ----------
    N : int
        Cantidad de spines del sistema. 
    J : float
        Escala energética que determina la interacción ferromagnética.
    g : float
        Parámetro energético del campo transversal.

    Returns
    -------
    np.ndarray
        Matriz hamiltoniana del sistema.
    """ 
    # Matriz identidad 
    I = np.array([[1, 0], [0, 1]])
    # Matrices de Pauli, necesarias para el calculo
    sigmaX = np.array([[0, 1],[1, 0]])
    sigmaZ = np.array([[1, 0], [0, -1]])

    # Parte del hamiltoniano que involucra la matriz sigmaZ
    Hamilton_z = np.zeros((2**N, 2**N), dtype=np.float128)
    
    # Sumatoria
    for i in range(N-1):
        # Productoria de Kronecker
        for j in range(N):

            if i == 0 and j == 0:
                matriz_z = sigmaZ
            if i != 0 and j == 0:
                matriz_z = I

            if (j == i or j == i + 1) and j != 0:
                matriz_z = np.kron(matriz_z, sigmaZ)
            if (j != i and j != i + 1) and j != 0:
                matriz_z = np.kron(matriz_z, I)

        Hamilton_z += matriz_z

    # Parte del hamiltoniano que involucra sigmaX
    Hamilton_x = np.zeros((2**N, 2**N), dtype=np.float128)

    # Sumatoria
    for i in range(N):
        # Productoria de Kronecker
        for j in range(N):

            if i == 0 and j == 0:
                matriz_x = sigmaX
            if i != 0 and j == 0:
                matriz_x = I

            if j == i and j != 0:
                matriz_x = np.kron(matriz_x, sigmaX)
            if j != i and j != 0:
                matriz_x = np.kron(matriz_x, I)

        Hamilton_x += matriz_x
    Hamilton = np.zeros((2**N, 2**N), dtype=np.float128)
    Hamilton -= J * Hamilton_z + g * Hamilton_x
    return Hamilton


def main():
    J = 1.0
    g = 1.0
    N = 5
    time = 100
    tamaño_paso = 0.1
    posicion_1_en_psi = 0

    psi = np.zeros(2**N, dtype=complex)
    psi[posicion_1_en_psi] = 1

    Hamilton = calculo_Hamiltoniano(N,J,g)

    for i in range(time):
        psi = RK4(Hamilton, psi, tamaño_paso)

    print("psi y norma con g = 1.0")
    print(psi)
    print(np.linalg.norm(psi))

    psi = np.zeros(2**N, dtype=complex)
    g = 0.5
    Hamilton = calculo_Hamiltoniano(N,J,g)

    for i in range(time):
        psi = RK4(Hamilton, psi, tamaño_paso)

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

# main()

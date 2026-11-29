#!/usr/bin/env python3
import numpy as np
import numpy.typing as npt
import matplotlib.pyplot as plt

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

def IsingGraphRK4(N: int, J: float, g: float, psi_0: npt.NDArray[np.complex128],
                  h: float=0.1, tFinal: float=10.0) -> None:
    """
    Utiliza las herramientas RK4 y calculo_Hamiltoniano para solucionar el estado en instancias futuras y grafica las probabilidades en un mapa de calor.
    El eje horizontal es el tiempo, el eje vertical representa las configuraciones de spin y el color representa la probabilidad.

    Parameters
    ----------
    N : int
        Cantidad de spines del sistema.
    J : float
        Escala energética que determina la interacción ferromagnética.
    g : float
        Parámetro energético del campo transversal.
    psi_0 : np.ndarray
        Configuración de probailidad inicial.
    h : float
        Tamaño de cada paso temporal, por defecto es 0.1.
    tFinal : float
        Tiempo final de la dinámica.
    """
    # Calculo del hamiltoniano
    hamilton = calculo_Hamiltoniano(N, J, g)

    # Número de Iteraciones
    nPasos = round(tFinal / h) + 1

    # Arrays de tiempo y probabilidades
    tVals = h * np.arange(nPasos)
    probs = np.zeros((nPasos, psi_0.size))  # Aquí se guardan los vectores de estado

    # Las configuraciones se representan por su índice en psi
    configs = np.arange(psi_0.size)

    psi = psi_0.astype(np.complex128)   # copia, no modifica el original
    probs[0] = np.abs(psi) ** 2

    # Aplicación de RK4
    for i in range(1, nPasos):
          psi = RK4(hamilton, psi, h)
          probs[i] = np.abs(psi) ** 2

    # Mapa de calor: filas = configuraciones, columnas = tiempo
    fig, ax = plt.subplots(figsize=(8, 5))
    mesh = ax.pcolormesh(tVals, configs, probs.T, shading="nearest",
                         cmap="inferno", vmin=0, vmax=1)
    ax.set_xlabel("Tiempo")
    ax.set_ylabel("Configuración (índice)")
    fig.colorbar(mesh, ax=ax, label="Probabilidad")
    plt.show()

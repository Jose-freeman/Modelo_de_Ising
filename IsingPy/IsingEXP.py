#!/usr/bin/env python3
import numpy as np
import numpy.typing as npt
import matplotlib.pyplot as plt
from scipy.special import jv

def pauli_z(s: int, i: int) -> int:
    """
    Retorna el valor propio de sigma^z en el sitio i para la configuración s,
    que se codifica como un entero cuyos bits son los espines

    Argc:
        s (int): configuración de espines codificado como entero.
        i (int): índice del sitio (bit) en el rango [0, n).

    Returns:
        int: +1 si el bit i de s es 0, -1 si es 1.
    """
    return 1 - 2 * ((s >> i) & 1)

def pauli_x(s: int, i: int) -> int:
    """
    Retorna el indice de la configuración resultante al aplicar sigma^x en el
    sitio i de la configuración s.

    Argc:
        s (int): configuración de espines codificado como entero.
        i (int): índice del sitio (bit) en el rango [0, n).

    Returns:
        int: s con el bit i invertido.
    """
    return s ^ (1 << i)  

def aplicar_HIsing(psi: npt.NDArray[np.complex128], n: int, j: float, g: float) -> npt.NDArray[np.complex128]: 
    """
    Calcula Hψ sin necesidad de construir la matriz 2^N por 2^N

    El término de la interacción es diagonal y el término del campo es la suma
    de las amplitudes de las configuraciones con un espín invertido.

    Args:
        psi (ndarray): Vector de estado de longitud 2ⁿ.
        n (int): Número de espines.
        j (float): Constante de acoplamiento de Ising.
        g (float): Intensidad del campo transversal.

    Returns:
        ndarray: Vector Hψ de longitud 2^N (no modifica psi). 
    """
    phi = np.zeros(len(psi), dtype=np.complex128)
    for s in range(2**n):
        campo = 0
        interaccion = 0
        for i in range(n):
            s_new = pauli_x(s, i)
            campo += -g * psi[s_new]
            interaccion +=  -j *  pauli_z(s, i) * pauli_z(s, (i+1) % n)
        phi[s] = campo + psi[s] * interaccion
    return phi

def chebyshevState_Ising(propagadorActual: npt.NDArray[np.complex128],
                         propagadorAnterior: npt.NDArray[np.complex128], n: int,
                         j: float, g: float) -> npt.NDArray[np.complex128]:
    """
    Siguiente vector de la recurrencia de Chebyshev.

        Args:
            propagadorActual (ndarray): T_kψ₀.
            propagadorAnterior (ndarray): T_{k-1}ψ₀.
            n (int): Número de espines.
            j (float): Acoplamiento de Ising, ya reescalado (ver ``exp``).
            g (float): Campo transversal, ya reescalado (ver ``exp``).

        Returns:
            ndarray: Siguiente vector de la recurrencia.
    """
    return 2 * aplicar_HIsing(propagadorActual, n, j, g) - propagadorAnterior

def coefBessel(k: int, x: float) -> complex:
    """
    Coeficiente k-ésimo de la expansión de exp(-i x z) en polinomios de
    Chebyshev.

    Args:
        k (int): Orden del término.
        x (float): Argumento de las funciones de Bessel.

    Returns:
        complex: coeficiente de Bessel.
    """
    if k == 0:
        return jv(0,x)
    return 2 * (-1j)**k * jv(k,x)

def exp(m: int, psi0: npt.NDArray[np.complex128], n: int, j: float, g: float, t:
        float) -> npt.NDArray[np.complex128]:
    """
    Calcula ψ(t) = exp(-i H t) ψ₀ con una serie de Chebyshev de ``m`` términos

    Args:
        m (int): Número de términos de la serie.
        psi0 (ndarray): Estado inicial de longitud 2ⁿ.
        n (int): Número de espines.
        j (float): Acoplamiento de Ising (sin reescalar).
        g (float): Campo transversal (sin reescalar).
        t (float): Tiempo de evolución.

    Returns:
        ndarray: estado ψ(t) de longitud 2ⁿ.
    """
    norm = n * (abs(j) + abs(g))
    propagador0 = psi0.copy()
    jScaled = j/norm
    gScaled = g/norm
    propagador1 = aplicar_HIsing(psi0, n, jScaled, gScaled)    
    psi = coefBessel(0, t * norm) * propagador0
    psi += coefBessel(1, t* norm) * propagador1
    for k in range(2, m):
        propagador = chebyshevState_Ising(propagador1, propagador0, n, jScaled, gScaled)
        psi += coefBessel(k, t * norm) * propagador
        propagador0 = propagador1
        propagador1 = propagador
    return psi

def isingGraphEXP(m: int, psi_0: npt.NDArray[np.complex128], n: int, j: float,
                  g: float, h: float=0.1, tFinal: float=10) -> None:
        """
        Utiliza la función exp para solucionar el estado en instancias futuras.
        Grafica las probabilidades en un mapa de calor: el eje horizontal representa
        el tiempo, el vertical son las configraciones de spin y el color representa
        la probabilidad.

        Argc:
            m (int): Número de términos de la serie de Chebyshev (ver ``exp``).
            psi_0 (ndarray): Estado inicial de longitud 2ⁿ (no se modifica).
            n (int): Número de espines.
            j (float): Acoplamiento de Ising.
            g (float): Campo transversal.
            h (float): Paso temporal entre instantes graficados. Por defecto es
            0.1.
            tFinal (float): Tiempo final de la evolución. Por defecto es 10.
        """

        # Número de Iteraciones
        nPasos = round(tFinal / h) + 1

        # Arrays de tiempo y probabilidades
        tVals = h * np.arange(nPasos)
        probs = np.zeros((nPasos, psi_0.size))  # Aquí se guardan los vectores de probabilidad

        # Las configuraciones se representan por su índice en psi
        configs = np.arange(psi_0.size)

        psi = psi_0.astype(np.complex128)   # copia, no modifica el original
        probs[0] = np.abs(psi) ** 2
        
        t = 0.0
        # Aplicación de la función exponencial
        for i in range(1, nPasos):
            t += h
            psi = exp(m, psi_0, n, j, g, t)
            probs[i] = np.abs(psi) ** 2

        # Mapa de calor: filas = configuraciones, columnas = tiempo
        fig, ax = plt.subplots(figsize=(8, 5))
        mesh = ax.pcolormesh(tVals, configs, probs.T, shading="nearest",
                         cmap="inferno", vmin=0, vmax=1)
        ax.set_xlabel("Tiempo")
        ax.set_ylabel("Configuración (índice)")
        fig.colorbar(mesh, ax=ax, label="Probabilidad")
        plt.show()

# Guardé los resultados por aparte.

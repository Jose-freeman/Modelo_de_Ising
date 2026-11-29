import numpy as np
from scipy.special import jv

def pauli_z(s, i):
    return 1 - 2 * ((s >> i) & 1)

def pauli_x(s, i):
    return s ^ (1 << i)  

def aplicar_HIsing(psi, n, j, g): 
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

def chebyshevState_Ising(propagadorActual, propagadorAnterior, n, j, g):
    return 2 * aplicar_HIsing(propagadorActual, n, j, g) - propagadorAnterior

def coefBessel(k, x):
    if k == 0:
        return jv(0,x)
    return 2 * (-1j)**k * jv(k,x)

def exp(m, psi0, n, j, g, t):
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
psi0 = np.array([1, 0, 0, 0], dtype=np.complex128)

t = np.pi / (2 * np.sqrt(5))

resultado = exp(50, psi0, 2, 2, 1, t)

fase = np.exp(4j * t)

exacto = np.array([
    (fase - 1)/2,
    0,
    0,
    -(1 + fase)/2
])

print(resultado)
print(exacto)
print("Error:", np.linalg.norm(resultado - exacto))

# Módulo de RK4 (Recomendable para visualizar la dinámica)
## Construcción del Hamiltoniano directamente

El módulo `IsingRK4` contiene la función `calculo_Hamiltoniano()`, toma
como parámetros: la cantidad de espines $N$, la escala energética de interacción
ferromagnética $J$ y el parámetro energético de campo transversal $g$.

El valor de retorno de la función es una matriz de dimensión $2^N$ que
corresponde al hamitloniano.

`>>> calculo_Hamiltoniano(2, 1.5, 1)`

`[[-1.5 -1.  -1.   0. ]
 [-1.   1.5  0.  -1. ]
 [-1.   0.   1.5 -1. ]
 [ 0.  -1.  -1.  -1.5]]`

## Implementación de RK4

Evidentemente, `IsingRK4` contiene una función que implementa RK4 para
calcular el estado del sistema en un instante futuro. La función se llama `RK4()`,
toma como primer parámetro el hamiltoniano del sistema, el estado actual $|\psi\rangle$ y un paso temporal $h$.
El valor de retorno de la función es un *ndarray* que corresponde al vector de
estado en un cierto instante del futuro. Valores de $h$ pequeños garantizan
mejores resultados pero el costo en velocidad será alto.

## Visualización de Resultados para RK4

El módulo `IsingRK4` contiene la función `IsingGraphRK4()`. Esta función
utiliza directamente las funciones `calculo_Hamiltoniano()` y `RK4()`. Dicha
función recibe como parámetros: la cantidad de espines $N$, la escala energética de interacción
ferromagnética $J$, el parámetro energético de campo transversal $g$, un estado
inicial $|\psi\rangle(0)$, el paso temporal de la función $h$ (por defecto este
es 0.1) y el tiempo final (por defecto es 10).

La función utiliza la librería `matplotlib.pyplot` para elaborar una gráfica de
tipo *mapa de calor*. El eje horizontal de la gráfica representa el tiempo, el
eje vertical representa los posibles estados del sistema (cada uno de estos
estados está representado por el índice del vector de estado) y el color de la
gráfica representa la probabilidad del estado: el mínimo es 0 y el máximo es 1.

# Módulo para exponencial (Recomendable para calcular el estado en algún tiempo arbitrario)

Este módulo no calcula el hamiltoniano directamente.

## Cálculo de $\hat{H}|\psi\rangle$

El módulo `Ising.EXP` tiene la función `aplicar_HIsing()`, esta función se encarga de calcular $\hat{H}|\psi\rangle$ utilizando como parámetros un cierto vector de estado $|\psi\rangle$, la dimensión de dicho vector de estado $n$ y los parámetros $J$ y $g$. Esta función no construye el hamiltoniano directamente, por lo que constituye una ventaja a nivel computacional. Esta función utiliza las otras dos funciones `pauli_x` y `pauli_z`.

## Cálculo de la exponencial

Calcula $|\psi(t)\rangle$ para un cierto tiempo de interés $t$ con la función `exp()`. Para ello utiliza una serie de Chebyshev de $m$ términos. Para poder aplicar la serie de Chebyshev son necesarias las funciones `chebyshevState_Ising` y `coefBessel`. El usuario solo debe poner como parámetros la cantidad $m$ de propagadores de Chebyshev (una cantidad alta garantiza mejores resultados), algún estado inicial $|\psi(0)\rangle$ así como su dimensión $N$, los parámetros $J$ y $g$ y el tiempo de interés $t$.

`>>> psi_0 = np.zeros(2**2, dtype=np.complex128)
     psi_0[2] = 1.0
     print(exp(100, psi_0, 2, 1, -2, 3)) `

`[-6.03438058e-17-0.33599381j -1.50107563e-01-0.30770465j
  8.10062723e-01-0.02828915j -6.03438058e-17-0.33599381j]`

## Visualización de la dinámica para el desarrollo de la exponencial.

La implementación de la función `isingGraphEXP()` es similar al de `IsingGraphRK4()`, el usuario debe introducir como parámetros: la cantidad $m$ de propagadores de Chebyshev que aparecen en el desarrollo de la exponencial, algún estado inicial, la cantidad de espínes del estado y los parámetros energéticos. El espaciamiento temporal $h$ es por defecto 0.1, pero puede modificarse. Asímismo, el tiempo final es por defecto 10.


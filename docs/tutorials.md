# Construcción del Hamiltoniano

El módulo `IsingRK4.py` contiene la función `calculo_Hamiltoniano()`, toma
como parámetros: la cantidad de espines $N$, la escala energética de interacción
ferromagnética $J$ y el parámetro energético de campo transversal $g$.

El valor de retorno de la función es una matriz de dimensión $2^N$ que
corresponde al hamitloniano.

`>>> calculo_Hamiltoniano(2, 1.5, 1)`

`[[-1.5 -1.  -1.   0. ]
 [-1.   1.5  0.  -1. ]
 [-1.   0.   1.5 -1. ]
 [ 0.  -1.  -1.  -1.5]]`

# Implementación de RK4

Evidentemente, `IsingRK4.py` contiene una función que implementa RK4 para
calcular el estado del sistema en un instante futuro. La función se llama `RK4()`,
toma como primer parámetro el hamiltoniano del sistema, el estado actual $|\psi\rangle$ y un paso temporal $h$.
El valor de retorno de la función es un *ndarray* que corresponde al vector de
estado en un cierto instante del futuro. Valores de $h$ pequeños garantizan
mejores resultados pero el costo en velocidad puede ser alto.

# Visualización de Resultados

El módulo `IsingRK4.py` contiene la función `IsingGraphRK4()`. Esta función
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



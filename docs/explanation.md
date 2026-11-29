Esta librería utiliza dos métodos para poder calcular y visualizar la dinámica
del modelo de Ising cuántico.

Dicho modelo tiene la finalidad de calcular el estado de una grilla
unidimensional de $N$ espines (o electrones). El estado $\psi$ para tiempos futuros se
rige bajo la ecución de Schrödinger ($\hbar=1$), cada componente del vector $\psi$ representa una amplitud de probabilidad para un determinado estado.
$$
\frac{\partial |\psi\rangle}{\partial t} = -i \hat{H} |\psi\rangle
$$
Dicha ecuación puede resolverse numéricamente utilizando el método de RK4, lo
cual corresponde a uno de los métodos de esta librería.

No obstante, la ecuación también puede resolverse por su solución formal
$$
|\psi\rangle = e^{-i \hat{H}(t-t_0)}|\psi(0)\rangle
$$
para este caso hay que evaluar la exponencial $e^{-i \hat{H}(t-t_0)}$, este es
el segundo método que implementa la librería.

El valor del hamiltoniano de dimensión $2^N$ ($N$ siendo la cantidad de espines), corresponde a
$$
\hat{H} = -J\sum_{i=1}^N \sigma_i^z \sigma_{i+1}^z - g\sum_{i=1}^N\sigma_i^x
$$
las matrices $\sigma_i^\alpha$ corresponden a una productoria tensorial que
involucra las matrices de Pauli.

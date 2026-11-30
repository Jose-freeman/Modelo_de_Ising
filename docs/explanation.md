Esta librería utiliza dos métodos para poder calcular y visualizar la dinámica
del modelo de Ising cuántico.

# Ecuación de Schrödinger y el Hamiltoniano

El modelo de Ising tiene la finalidad de calcular el estado de una grilla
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
para este caso hay que evaluar la exponencial $e^{-i \hat{H}(t-t_0)}$. 

El valor del hamiltoniano de dimensión $2^N$ ($N$ siendo la cantidad de espines), corresponde a
$$
\hat{H} = -J\sum_{i=1}^N \sigma_i^z \sigma_{i+1}^z - g\sum_{i=1}^N\sigma_i^x
$$
las matrices $\sigma_i^\alpha$ corresponden a una productoria tensorial que
involucra las matrices de Pauli.

# Forma alternativa para Hamiltoniano

Cada espín puede tener dos estados, up o down. Se le puede asignar de manera binaria un número a cada estado. Las matrices de Pauli en $x$ e $y$ tienen dos funciones: las de $x$ hacen que el espín pase de up a down o viceversa, en cambio, la de $z$ retorna un valor asociado a la posición de un espín. Para aplicar esto a cada espín se puede utilizar una **función en lugar de una matriz**. Por ejemplo, para la matriz en $x$ lo que pasa es que se cambia la probabilidad de un estado por la de otro. Lo que hacemos es operaciones lógicas de bits, para modificar los bits de los índices. La matriz en $z$ identifica si es up o down y se le asigna un signo en específico. Esta forma alternativa se utiliza en la implementación de desarrollo de exponencial.

# Implementación de RK4

La libería contiene una implementación de RK4 para resolver la ecuación de Schrödinger directamente. En esta implementación se construye un Hamiltoniano el cual se utiliza para calcular el vector de estado en instantes futuros. Es recomendable esta implementación para visualizar la dinámica del sistema.

# Implementación de desarrollo de exponencial (propagadores de Chebyshev)

Aquí se utiliza el método de propagación de Chebyshev en lugar de hacer un desarrollo de Taylor de la exponencial, en resumen, lo que se implementó fue
$$
|\psi(t)\rangle \approx \sum_{k=0}^{m-1}c_k(\alpha t) |\phi_k\rangle
$$
con $\alpha = n(|J|+|g|)$. $c_k(\alpha t)$ es un coeficiente de Bessel, esto es algo que ya está implementado en *SciPy* y este módulo aprovecha dicha implementación.

Los $|\phi_k\rangle$ se llaman propagadores de Chebyshev, estos pueden obtenerse de forma recurrente

$$|\phi_{k+1}\rangle = 2\hat{H}_s|\phi_k\rangle-|\phi_{k-1}\rangle$$

Notar que $\hat{H}_s$ no es el Hamiltoniano de antes, sino una versión escalada que toma como parámetros $J/\alpha$ y $g/\alpha$ en lugar de $J$ y $g$. Para poder aplicar la recurrencia, tenemos $|\phi_0\rangle = |\psi_0\rangle$ y $|\phi_1\rangle = \hat{H}_s|\psi_0\rangle$.

Este método tiene una ventaja frente a un desarrollo de Taylor de la exponencial, pues un desarrollo directo involucra multiplicaciones matriciales con matrices de orden $2^N$, esto tiene una complejidad computacional de orden $M 4^N$, donde $M$ es la cantidad de términos de la suma. En este caso, la complejidad baja, pues ya no se efectúan multiplicaciones entre matrices sino entre una matriz de dimensión $2^N$ y un vector de dimensión $2^N$. Esta implementación es recomendable para calcular un estado en algún tiempo arbitrario.



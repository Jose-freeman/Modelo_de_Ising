#include "Matriz.hpp"
#include <cmath>

Matriz::Matriz() {
    filas = 0;
    cols = 0;
}

Matriz::Matriz(size_t f, size_t c) {
    filas = f;
    cols = c;
    datos.resize(f * c, complex(0.0, 0.0));
}

Matriz::Matriz(const Matriz &obj) {
    filas = obj.filas;
    cols = obj.cols;
    datos = obj.datos;
}

Matriz &Matriz::operator=(const Matriz &obj) {
    if (this != &obj) {
        filas = obj.filas;
        cols = obj.cols;
        datos = obj.datos;
    }
    return *this;
}

Matriz::~Matriz() {
}

complex &Matriz::operator()(size_t i, size_t j) {
    return datos[i * cols + j];
}

const complex &Matriz::operator()(size_t i, size_t j) const {
    return datos[i * cols + j];
}

size_t Matriz::getFilas() const { return filas; }
size_t Matriz::getCols() const { return cols; }

Matriz Matriz::operator+(const Matriz &obj) const {
    Matriz res(filas, cols);
    for (size_t i = 0; i < datos.size(); ++i) {
        res.datos[i] = datos[i] + obj.datos[i];
    }
    return res;
}

Matriz Matriz::operator-(const Matriz &obj) const {
    Matriz res(filas, cols);
    for (size_t i = 0; i < datos.size(); ++i) {
        res.datos[i] = datos[i] - obj.datos[i];
    }
    return res;
}

Matriz Matriz::operator*(const complex &escalar) const {
    Matriz res(filas, cols);
    for (size_t i = 0; i < datos.size(); ++i) {
        res.datos[i] = datos[i] * escalar;
    }
    return res;
}

Matriz Matriz::operator*(double escalar) const {
    Matriz res(filas, cols);
    for (size_t i = 0; i < datos.size(); ++i) {
        res.datos[i] = datos[i] * escalar;
    }
    return res;
}

std::vector<complex> Matriz::operator*(const std::vector<complex> &vec) const {
    std::vector<complex> res(filas, complex(0.0, 0.0));
    for (size_t i = 0; i < filas; ++i) {
        complex suma(0.0, 0.0);
        for (size_t j = 0; j < cols; ++j) {
            suma = suma + ((*this)(i, j) * vec[j]);
        }
        res[i] = suma;
    }
    return res;
}

Matriz Matriz::kron(const Matriz &obj) const {
    Matriz res(filas * obj.filas, cols * obj.cols);
    complex cero(0.0, 0.0);

    for (size_t i = 0; i < filas; ++i) {
        for (size_t j = 0; j < cols; ++j) {
            complex valA = (*this)(i, j);
            if (valA == cero) continue;

            for (size_t k = 0; k < obj.filas; ++k) {
                for (size_t l = 0; l < obj.cols; ++l) {
                    res(i * obj.filas + k, j * obj.cols + l) = valA * obj(k, l);
                }
            }
        }
    }
    return res;
}

std::vector<complex> sumarVectores(const std::vector<complex> &a, const std::vector<complex> &b) {
    std::vector<complex> res(a.size());
    for (size_t i = 0; i < a.size(); ++i) {
        res[i] = a[i] + b[i];
    }
    return res;
}

std::vector<complex> multiplicarEscalarVector(const complex &esc, const std::vector<complex> &v) {
    std::vector<complex> res(v.size());
    for (size_t i = 0; i < v.size(); ++i) {
        res[i] = v[i] * esc;
    }
    return res;
}

std::vector<complex> multiplicarRealVector(double esc, const std::vector<complex> &v) {
    std::vector<complex> res(v.size());
    for (size_t i = 0; i < v.size(); ++i) {
        res[i] = v[i] * esc;
    }
    return res;
}

complex productoInterno(const std::vector<complex> &psi, const std::vector<complex> &phi) {
    complex suma(0.0, 0.0);
    for (size_t i = 0; i < psi.size(); ++i) {
        complex psi_conj = psi[i];
        psi_conj.conj();
        suma = suma + (psi_conj * phi[i]);
    }
    return suma;
}


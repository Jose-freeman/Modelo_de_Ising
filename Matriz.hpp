#ifndef MATRIZ_HPP
#define MATRIZ_HPP

#include <vector>
#include <cstddef>
#include "complex.hpp"

class Matriz {
 private:
    size_t filas;
    size_t cols;
    std::vector<complex> datos;

 public:
    Matriz();
    Matriz(size_t f, size_t c);
    Matriz(const Matriz &obj);
    Matriz &operator=(const Matriz &obj);
    ~Matriz();

    complex &operator()(size_t i, size_t j);
    const complex &operator()(size_t i, size_t j) const;
    size_t getFilas() const;
    size_t getCols() const;

    Matriz operator+(const Matriz &obj) const;
    Matriz operator-(const Matriz &obj) const;
    Matriz operator*(const complex &escalar) const;
    Matriz operator*(double escalar) const;
    std::vector<complex> operator*(const std::vector<complex> &vec) const;
    Matriz kron(const Matriz &obj) const;
};

std::vector<complex> sumarVectores(const std::vector<complex> &a, const std::vector<complex> &b);
std::vector<complex> multiplicarEscalarVector(const complex &esc, const std::vector<complex> &v);
std::vector<complex> multiplicarRealVector(double esc, const std::vector<complex> &v);
complex productoInterno(const std::vector<complex> &psi, const std::vector<complex> &phi);

#endif


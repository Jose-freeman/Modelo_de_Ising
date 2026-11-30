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
    Matriz(Matriz &&obj) = default;
    Matriz &operator=(Matriz &&obj) = default;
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

// Operadores sobrecargados para vectores |psi>
std::vector<complex> operator+(const std::vector<complex> &a, const std::vector<complex> &b);
std::vector<complex> operator*(const complex &esc, const std::vector<complex> &v);
std::vector<complex> operator*(double esc, const std::vector<complex> &v);
double normaVec(const std::vector<complex> &psi);

#endif


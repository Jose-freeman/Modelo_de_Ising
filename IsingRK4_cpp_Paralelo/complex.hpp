#ifndef COMPLEX_HPP
#define COMPLEX_HPP

#include <iostream>

class complex {
 private:
    double real;
    double imag;

 public:
    complex();
    complex(double a, double b);
    complex(const complex &obj) = default;
    complex &operator=(const complex &obj) = default;
    ~complex() = default;

    double getReal() const;
    double getImag() const;
    double norm() const;
    void conj();

    complex operator+(const complex &obj) const;
    complex operator-(const complex &obj) const;
    complex operator*(const complex &obj) const;
    complex operator*(double escalar) const;
    complex operator/(const complex &obj) const;
    bool operator==(const complex &obj) const;

    void print() const;
};

#endif


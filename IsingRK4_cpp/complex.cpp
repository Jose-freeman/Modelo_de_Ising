#include "complex.hpp"
#include <iostream>
#include <cmath>

complex::complex() {
    real = 0.0;
    imag = 0.0;
}

complex::complex(double a, double b) {
    real = a;
    imag = b;
}

complex::complex(const complex &obj) {
    real = obj.real;
    imag = obj.imag;
}

complex &complex::operator=(const complex &obj) {
    real = obj.real;
    imag = obj.imag;
    return *this;
}

complex::~complex() {
}

double complex::getReal() const {
    return real;
}

double complex::getImag() const {
    return imag;
}

double complex::norm() const {
    double sumCuad = real * real + imag * imag;
    return std::sqrt(sumCuad);
}

void complex::conj() {
    imag = -imag;
}

complex complex::operator+(const complex &obj) const {
    complex a(real + obj.real, imag + obj.imag);
    return a;
}

complex complex::operator-(const complex &obj) const {
    complex a(real - obj.real, imag - obj.imag);
    return a;
}

complex complex::operator*(const complex &obj) const {
    complex a(real * obj.real - imag * obj.imag, real * obj.imag + imag * obj.real);
    return a;
}

complex complex::operator*(double escalar) const {
    complex a(real * escalar, imag * escalar);
    return a;
}

complex complex::operator/(const complex &obj) const {
    double denom = (obj.real * obj.real + obj.imag * obj.imag);
    complex a((real * obj.real + imag * obj.imag) / denom, (-real * obj.imag + imag * obj.real) / denom);
    return a;
}

bool complex::operator==(const complex &obj) const {
    return (real == obj.real && imag == obj.imag);
}

void complex::print() const {
    std::cout << real << "+" << imag << "i" << std::endl;
}


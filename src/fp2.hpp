#ifndef FP2_HPP
#define FP2_HPP

#include "fp.hpp"

namespace zkp {

// Fp2 = Fp[u] / (u^2 + 1)
// Elements are of the form a + bu
class Fp2 {
public:
    Fp a, b;

    Fp2() : a(BigInt(0)), b(BigInt(0)) {}
    Fp2(const Fp& _a) : a(_a), b(BigInt(0)) {}
    Fp2(const Fp& _a, const Fp& _b) : a(_a), b(_b) {}

    bool operator==(const Fp2& other) const { return a == other.a && b == other.b; }
    bool operator!=(const Fp2& other) const { return !(*this == other); }
    
    bool is_zero() const { return a.is_zero() && b.is_zero(); }

    Fp2 operator+(const Fp2& other) const { return Fp2(a + other.a, b + other.b); }
    Fp2 operator-(const Fp2& other) const { return Fp2(a - other.a, b - other.b); }
    
    // (a + bu)(c + du) = (ac - bd) + (ad + bc)u
    Fp2 operator*(const Fp2& other) const {
        Fp ac = a * other.a;
        Fp bd = b * other.b;
        Fp ad_plus_bc = (a + b) * (other.a + other.b) - ac - bd;
        return Fp2(ac - bd, ad_plus_bc);
    }

    Fp2 conjugate() const { return Fp2(a, Fp(BigInt(0)) - b); }
    Fp2 frobenius_map(size_t i) const {
        if (i % 2 == 0) return *this;
        return conjugate();
    }

    // Inverse using the norm: (a + bu)^-1 = (a - bu) / (a^2 + b^2)
    Fp2 inverse() const {
        Fp norm_inv = (a * a + b * b).inverse();
        return Fp2(a * norm_inv, (Fp(BigInt(0)) - b) * norm_inv);
    }

    Fp2 sqrt() const;

    Fp2 pow(const BigInt& exp) const {
        Fp2 res(Fp(BigInt(1)));
        Fp2 base = *this;
        BigInt e = exp;
        while (!e.is_zero()) {
            if ((e.words[0] & 1) == 1) res = res * base;
            base = base * base;
            e = e >> 1;
        }
        return res;
    }
    
    // Multiplication by non-residue xi = u + 1 for Fp6
    // (a + bu) * (u + 1) = a + bu + au + bu^2 = a + bu + au - b = (a - b) + (a + b)u
    Fp2 mul_by_xi() const {
        return Fp2(a - b, a + b);
    }
};

} // namespace zkp

#endif // FP2_HPP

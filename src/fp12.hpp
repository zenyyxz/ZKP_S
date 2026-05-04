#ifndef FP12_HPP
#define FP12_HPP

#include "fp6.hpp"

namespace zkp {

// Fp12 = Fp6[w] / (w^2 - v)
// Elements are of the form a + bw
class Fp12 {
public:
    Fp6 a, b;

    Fp12() : a(), b() {}
    Fp12(const Fp6& _a) : a(_a), b() {}
    Fp12(const Fp6& _a, const Fp6& _b) : a(_a), b(_b) {}

    bool operator==(const Fp12& other) const { return a == other.a && b == other.b; }
    bool operator!=(const Fp12& other) const { return !(*this == other); }

    Fp12 operator+(const Fp12& other) const { return Fp12(a + other.a, b + other.b); }
    Fp12 conjugate() const { return Fp12(a, Fp6() - b); }

    Fp12 frobenius_map(size_t i) const {
        Fp6 a_f = a.frobenius_map(i);
        Fp6 b_f = b.frobenius_map(i);
        
        if (i == 1) {
            static const Fp2 h1(Fp(BigInt("0x1904d3bf02bb0667c231beb4202c0d1f0fd603fd3cbd5f4f7b2443d784bab9c4f67ea53d63e7813d8d0775ed92235fb8")), Fp(BigInt("0xfc3e2b36c4e03288e9e902231f9fb854a14787b6c7b36fec0c8ec971f63c5f282d5ac14d6c7ec22cf78a126ddc4af3")));
            return Fp12(a_f, b_f * Fp6(h1));
        } else if (i == 2) {
            static const Fp2 h2(Fp(BigInt("0x5f19672fdf76ce51ba69c6076a0f77eaddb3a93be6f89688de17d813620a00022e01fffffffeffff")), Fp(BigInt("0x0")));
            return Fp12(a_f, b_f * Fp6(h2));
        } else if (i == 3) {
            static const Fp2 h3(Fp(BigInt("0x135203e60180a68ee2e9c448d77a2cd91c3dedd930b1cf60ef396489f61eb45e304466cf3e67fa0af1ee7b04121bdea2")), Fp(BigInt("0x6af0e0437ff400b6831e36d6bd17ffe48395dabc2d3435e77f76e17009241c5ee67992f72ec05f4c81084fbede3cc09")));
            return Fp12(a_f, b_f * Fp6(h3));
        } else if (i == 6) {
            return conjugate();
        }
        return *this;
    }

    // (a + bw)(c + dw) = (ac + bdv) + (ad + bc)w
    Fp12 operator*(const Fp12& other) const {
        Fp6 ac = a * other.a;
        Fp6 bd = b * other.b;
        Fp6 ad_plus_bc = (a + b) * (other.a + other.b) - ac - bd;
        return Fp12(ac + bd.mul_by_v(), ad_plus_bc);
    }

    Fp12 inverse() const {
        // (a + bw)^-1 = (a - bw) / (a^2 - b^2v)
        Fp6 norm_inv = (a * a - (b * b).mul_by_v()).inverse();
        return Fp12(a * norm_inv, (Fp6() - b) * norm_inv);
    }

    Fp12 pow(const BigInt& exp) const {
        Fp12 res(Fp6(Fp2(Fp(BigInt(1)))));
        Fp12 base = *this;
        BigInt e = exp;
        while (!e.is_zero()) {
            if ((e.words[0] & 1) == 1) res = res * base;
            base = base * base;
            e = e >> 1;
        }
        return res;
    }
};

} // namespace zkp

#endif // FP12_HPP

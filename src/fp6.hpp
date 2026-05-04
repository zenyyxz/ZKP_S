#ifndef FP6_HPP
#define FP6_HPP

#include "fp2.hpp"

namespace zkp {

// Fp6 = Fp2[v] / (v^3 - xi) where xi = u + 1
// Elements are of the form a + bv + cv^2
class Fp6 {
public:
    Fp2 a, b, c;

    Fp6() : a(), b(), c() {}
    Fp6(const Fp2& _a) : a(_a), b(), c() {}
    Fp6(const Fp2& _a, const Fp2& _b, const Fp2& _c) : a(_a), b(_b), c(_c) {}

    bool operator==(const Fp6& other) const { return a == other.a && b == other.b && c == other.c; }
    bool operator!=(const Fp6& other) const { return !(*this == other); }

    Fp6 operator+(const Fp6& other) const { return Fp6(a + other.a, b + other.b, c + other.c); }
    Fp6 operator-(const Fp6& other) const { return Fp6(a - other.a, b - other.b, c - other.c); }

    // (a + bv + cv^2)(d + ev + fv^2) = (ad + (bf+ce)xi) + (ae + bd + cf*xi)v + (af + be + cd)v^2
    Fp6 operator*(const Fp6& other) const {
        Fp2 aa = a * other.a;
        Fp2 bb = b * other.b;
        Fp2 cc = c * other.c;

        Fp2 d_plus_e = other.a + other.b;
        Fp2 a_plus_b = a + b;
        Fp2 t1 = a_plus_b * d_plus_e - aa - bb;
        
        Fp2 e_plus_f = other.b + other.c;
        Fp2 b_plus_c = b + c;
        Fp2 t2 = b_plus_c * e_plus_f - bb - cc;

        Fp2 d_plus_f = other.a + other.c;
        Fp2 a_plus_c = a + c;
        Fp2 t3 = a_plus_c * d_plus_f - aa - cc;

        return Fp6(
            aa + t2.mul_by_xi(),
            t1 + cc.mul_by_xi(),
            t3 + bb
        );
    }

    Fp6 frobenius_map(size_t i) const {
        Fp2 a_f = a.frobenius_map(i);
        Fp2 b_f = b.frobenius_map(i);
        Fp2 c_f = c.frobenius_map(i);
        
        if (i == 1) {
            static const Fp2 g1(Fp(BigInt("0x0")), Fp(BigInt("0x1a0111ea397fe699ec02408663d4de85aa0d857d89759ad4897d29650fb85f9b409427eb4f49fffd8bfd00000000aaac")));
            static const Fp2 g2(Fp(BigInt("0x1a0111ea397fe699ec02408663d4de85aa0d857d89759ad4897d29650fb85f9b409427eb4f49fffd8bfd00000000aaad")), Fp(BigInt("0x0")));
            return Fp6(a_f, b_f * g1, c_f * g2);
        } else if (i == 2) {
            static const Fp2 g1(Fp(BigInt("0x5f19672fdf76ce51ba69c6076a0f77eaddb3a93be6f89688de17d813620a00022e01fffffffefffe")), Fp(BigInt("0x0")));
            static const Fp2 g2(Fp(BigInt("0x1a0111ea397fe699ec02408663d4de85aa0d857d89759ad4897d29650fb85f9b409427eb4f49fffd8bfd00000000aaac")), Fp(BigInt("0x0")));
            return Fp6(a_f, b_f * g1, c_f * g2);
        } else if (i == 3) {
            static const Fp2 g1(Fp(BigInt("0x0")), Fp(BigInt("0x1")));
            static const Fp2 g2(Fp(BigInt("0x1a0111ea397fe69a4b1ba7b6434bacd764774b84f38512bf6730d2a0f6b0f6241eabfffeb153ffffb9feffffffffaaaa")), Fp(BigInt("0x0")));
            return Fp6(a_f, b_f * g1, c_f * g2);
        }
        return *this;
    }
    
    // Conjugate for Fp6 (frobenius(3) is conjugate?)
    // No, frob(3) is conjugate in Fp6? 
    // In Fp6 = Fp2[v], frob(3) of a+bv+cv^2 is a_f3 + b_f3*v_f3 + c_f3*v_f3^2
    // v_f3 = v * xi^((p^3-1)/3) = v * FP6_G3_1
    Fp6 conjugate() const {
        return frobenius_map(3);
    }
    
    Fp6 inverse() const {
        Fp2 t0 = a * a - b * c.mul_by_xi();
        Fp2 t1 = c * c.mul_by_xi() - a * b;
        Fp2 t2 = b * b - a * c;

        Fp2 det = a * t0 + b * t2.mul_by_xi() + c * t1.mul_by_xi();
        Fp2 det_inv = det.inverse();

        return Fp6(t0 * det_inv, t1 * det_inv, t2 * det_inv);
    }

    Fp6 mul_by_v() const {
        return Fp6(c.mul_by_xi(), a, b);
    }
};

} // namespace zkp

#endif // FP6_HPP

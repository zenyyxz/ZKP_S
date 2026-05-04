#ifndef G1_HPP
#define G1_HPP

#include "fp.hpp"
#include <vector>

namespace zkp {

// G1: y^2 = x^3 + 4 over Fp
class G1 {
public:
    Fp x, y, z; // Jacobian coordinates
    bool is_infinity;

    G1() : x(BigInt(0)), y(BigInt(1)), z(BigInt(0)), is_infinity(true) {}
    G1(const Fp& _x, const Fp& _y) : x(_x), y(_y), z(BigInt(1)), is_infinity(false) {}
    
    static G1 identity() { return G1(); }

    bool operator==(const G1& other) const {
        if (is_infinity) return other.is_infinity;
        if (other.is_infinity) return false;
        
        // (X1/Z1^2, Y1/Z1^3) == (X2/Z2^2, Y2/Z2^3)
        // X1*Z2^2 == X2*Z1^2 AND Y1*Z2^3 == Y2*Z1^3
        Fp z1_2 = z * z;
        Fp z2_2 = other.z * other.z;
        if (x * z2_2 != other.x * z1_2) return false;
        
        Fp z1_3 = z1_2 * z;
        Fp z2_3 = z2_2 * other.z;
        return y * z2_3 == other.y * z1_3;
    }

    G1 operator+(const G1& other) const;
    G1 double_point() const;
    G1 operator*(const BigInt& scalar) const;

    static G1 msm(const std::vector<G1>& bases, const std::vector<BigInt>& scalars);

    bool is_on_curve() const;
    bool is_in_subgroup() const;

    // Point compression (48 bytes for BLS12-381 G1)
    std::vector<uint8_t> compress() const;
    static G1 decompress(const std::vector<uint8_t>& bytes);

    // Convert to affine
    void to_affine(Fp& ax, Fp& ay) const {
        if (is_infinity) {
            ax = Fp(BigInt(0));
            ay = Fp(BigInt(0));
            return;
        }
        Fp z_inv = z.inverse();
        Fp z_inv2 = z_inv * z_inv;
        ax = x * z_inv2;
        ay = y * (z_inv2 * z_inv);
    }
};

} // namespace zkp

#endif // G1_HPP

#ifndef G2_HPP
#define G2_HPP

#include "fp2.hpp"
#include <vector>

namespace zkp {

// G2: y^2 = x^3 + 4(1+u) over Fp2
class G2 {
public:
    Fp2 x, y, z;
    bool is_infinity;

    G2() : x(), y(Fp(BigInt(1))), z(), is_infinity(true) {}
    G2(const Fp2& _x, const Fp2& _y) : x(_x), y(_y), z(Fp(BigInt(1))), is_infinity(false) {}

    static G2 identity() { return G2(); }

    bool operator==(const G2& other) const {
        if (is_infinity) return other.is_infinity;
        if (other.is_infinity) return false;
        Fp2 z1_2 = z * z;
        Fp2 z2_2 = other.z * other.z;
        if (x * z2_2 != other.x * z1_2) return false;
        Fp2 z1_3 = z1_2 * z;
        Fp2 z2_3 = z2_2 * other.z;
        return y * z2_3 == other.y * z1_3;
    }

    G2 operator+(const G2& other) const;
    G2 double_point() const;
    G2 operator*(const BigInt& scalar) const;

    static G2 msm(const std::vector<G2>& bases, const std::vector<BigInt>& scalars);

    bool is_on_curve() const;
    bool is_in_subgroup() const;

    // Point compression (96 bytes for BLS12-381 G2)
    std::vector<uint8_t> compress() const;
    static G2 decompress(const std::vector<uint8_t>& bytes);

    void to_affine(Fp2& ax, Fp2& ay) const {
        if (is_infinity) {
            ax = Fp2();
            ay = Fp2();
            return;
        }
        Fp2 z_inv = z.inverse();
        Fp2 z_inv2 = z_inv * z_inv;
        ax = x * z_inv2;
        ay = y * (z_inv2 * z_inv);
    }
};

} // namespace zkp

#endif // G2_HPP

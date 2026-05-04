#include "g1.hpp"

namespace zkp {

G1 G1::double_point() const {
    if (is_infinity || y.is_zero()) return G1();

    // Jacobian doubling for a=0
    Fp x2 = x * x;
    Fp y2 = y * y;
    Fp y4 = y2 * y2;
    Fp s = x * y2 * Fp(BigInt(4));
    Fp m = x2 * Fp(BigInt(3));
    Fp x3 = m * m - s * Fp(BigInt(2));
    Fp y3 = m * (s - x3) - y4 * Fp(BigInt(8));
    Fp z3 = y * z * Fp(BigInt(2));

    G1 res;
    res.x = x3;
    res.y = y3;
    res.z = z3;
    res.is_infinity = false;
    return res;
}

G1 G1::operator+(const G1& other) const {
    if (is_infinity) return other;
    if (other.is_infinity) return *this;

    Fp z1_2 = z * z;
    Fp z2_2 = other.z * other.z;
    Fp u1 = x * z2_2;
    Fp u2 = other.x * z1_2;
    
    Fp z1_3 = z1_2 * z;
    Fp z2_3 = z2_2 * other.z;
    Fp s1 = y * z2_3;
    Fp s2 = other.y * z1_3;

    if (u1 == u2) {
        if (s1 == s2) return double_point();
        else return G1();
    }

    Fp h = u2 - u1;
    Fp r = s2 - s1;
    Fp h2 = h * h;
    Fp h3 = h2 * h;
    
    Fp x3 = r * r - h3 - u1 * h2 * Fp(BigInt(2));
    Fp y3 = r * (u1 * h2 - x3) - s1 * h3;
    Fp z3 = h * z * other.z;

    G1 res;
    res.x = x3;
    res.y = y3;
    res.z = z3;
    res.is_infinity = false;
    return res;
}

G1 G1::operator*(const BigInt& scalar) const {
    return G1::msm({*this}, {scalar});
}

G1 G1::msm(const std::vector<G1>& bases, const std::vector<BigInt>& scalars) {
    if (bases.size() != scalars.size()) throw std::invalid_argument("Size mismatch");
    if (bases.empty()) return G1::identity();

    const size_t window_size = 8;
    const size_t num_windows = (384 + window_size - 1) / window_size;
    const size_t num_buckets = (1 << window_size);

    G1 res = G1::identity();

    for (int w = num_windows - 1; w >= 0; --w) {
        for (size_t i = 0; i < window_size; ++i) res = res.double_point();

        std::vector<G1> buckets(num_buckets, G1::identity());
        for (size_t i = 0; i < bases.size(); ++i) {
            uint64_t scalar_window = 0;
            size_t bit_start = w * window_size;
            size_t word_idx = bit_start / 64;
            size_t bit_idx = bit_start % 64;

            scalar_window = (scalars[i].words[word_idx] >> bit_idx) & (num_buckets - 1);
            if (bit_idx + window_size > 64 && word_idx + 1 < 6) {
                size_t bits_from_next = bit_idx + window_size - 64;
                scalar_window |= (scalars[i].words[word_idx + 1] & ((1ULL << bits_from_next) - 1)) << (64 - bit_idx);
            }

            if (scalar_window > 0) {
                buckets[scalar_window] = buckets[scalar_window] + bases[i];
            }
        }

        G1 running_sum = G1::identity();
        G1 bucket_sum = G1::identity();
        for (int i = num_buckets - 1; i > 0; --i) {
            running_sum = running_sum + buckets[i];
            bucket_sum = bucket_sum + running_sum;
        }
        res = res + bucket_sum;
    }

    return res;
}

bool G1::is_on_curve() const {
    if (is_infinity) return true;
    Fp ax, ay;
    to_affine(ax, ay);
    // y^2 = x^3 + 4
    Fp x3 = ax * ax * ax;
    return ay * ay == x3 + Fp(BigInt(4));
}

bool G1::is_in_subgroup() const {
    if (is_infinity) return true;
    // P * r = O
    G1 res = (*this) * FrParams::MODULUS;
    return res.is_infinity;
}

std::vector<uint8_t> G1::compress() const {
    std::vector<uint8_t> res(48, 0);
    if (is_infinity) {
        res[0] |= 0x40; // infinity bit
        return res;
    }
    Fp ax, ay;
    to_affine(ax, ay);
    BigInt x_val = ax.to_bigint();
    
    for (size_t i = 0; i < 48; ++i) {
        res[47 - i] = (x_val.words[i / 8] >> ((i % 8) * 8)) & 0xFF;
    }
    
    // Set bits: [compressed, infinity, sort_bit]
    res[0] |= 0x80; // compressed bit
    
    // sort_bit: 1 if y > -y (lexicographical)
    // For Fp, -y = MODULUS - y
    if (ay.to_bigint() > (FpParams::MODULUS - ay.to_bigint())) {
        res[0] |= 0x20;
    }
    
    return res;
}

G1 G1::decompress(const std::vector<uint8_t>& bytes) {
    if (bytes.size() != 48) throw std::invalid_argument("Invalid G1 compression size");
    
    if (bytes[0] & 0x40) return G1::identity();
    
    std::vector<uint8_t> x_bytes = bytes;
    bool sort_bit = (x_bytes[0] & 0x20) != 0;
    x_bytes[0] &= 0x1F; // Clear flags
    
    BigInt x_val(0);
    for (size_t i = 0; i < 48; ++i) {
        x_val.words[i / 8] |= static_cast<uint64_t>(x_bytes[47 - i]) << ((i % 8) * 8);
    }
    
    Fp ax(x_val);
    // y^2 = x^3 + 4
    Fp y2 = ax * ax * ax + Fp(BigInt(4));
    Fp ay = y2.sqrt();
    
    if (ay * ay != y2) throw std::runtime_error("Point not on curve");
    
    bool ay_bit = ay.to_bigint() > (FpParams::MODULUS - ay.to_bigint());
    if (ay_bit != sort_bit) {
        ay = Fp(BigInt(0)) - ay;
    }
    
    G1 res(ax, ay);
    if (!res.is_on_curve()) throw std::runtime_error("Point not on curve after decompression");
    return res;
}

} // namespace zkp

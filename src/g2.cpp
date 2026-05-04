#include "g2.hpp"

namespace zkp {

G2 G2::double_point() const {
    if (is_infinity || y.is_zero()) return G2();

    Fp2 x2 = x * x;
    Fp2 y2 = y * y;
    Fp2 y4 = y2 * y2;
    Fp2 s = x * y2 * Fp(BigInt(4));
    Fp2 m = x2 * Fp(BigInt(3));
    Fp2 x3 = m * m - s * Fp(BigInt(2));
    Fp2 y3 = m * (s - x3) - y4 * Fp(BigInt(8));
    Fp2 z3 = y * z * Fp(BigInt(2));

    G2 res;
    res.x = x3;
    res.y = y3;
    res.z = z3;
    res.is_infinity = false;
    return res;
}

G2 G2::operator+(const G2& other) const {
    if (is_infinity) return other;
    if (other.is_infinity) return *this;

    Fp2 z1_2 = z * z;
    Fp2 z2_2 = other.z * other.z;
    Fp2 u1 = x * z2_2;
    Fp2 u2 = other.x * z1_2;
    
    Fp2 z1_3 = z1_2 * z;
    Fp2 z2_3 = z2_2 * other.z;
    Fp2 s1 = y * z2_3;
    Fp2 s2 = other.y * z1_3;

    if (u1 == u2) {
        if (s1 == s2) return double_point();
        else return G2();
    }

    Fp2 h = u2 - u1;
    Fp2 r = s2 - s1;
    Fp2 h2 = h * h;
    Fp2 h3 = h2 * h;
    
    Fp2 x3 = r * r - h3 - u1 * h2 * Fp(BigInt(2));
    Fp2 y3 = r * (u1 * h2 - x3) - s1 * h3;
    Fp2 z3 = h * z * other.z;

    G2 res;
    res.x = x3;
    res.y = y3;
    res.z = z3;
    res.is_infinity = false;
    return res;
}

G2 G2::operator*(const BigInt& scalar) const {
    return G2::msm({*this}, {scalar});
}

G2 G2::msm(const std::vector<G2>& bases, const std::vector<BigInt>& scalars) {
    if (bases.size() != scalars.size()) throw std::invalid_argument("Size mismatch");
    if (bases.empty()) return G2::identity();

    const size_t window_size = 8;
    const size_t num_windows = (384 + window_size - 1) / window_size;
    const size_t num_buckets = (1 << window_size);

    G2 res = G2::identity();

    for (int w = num_windows - 1; w >= 0; --w) {
        for (size_t i = 0; i < window_size; ++i) res = res.double_point();

        std::vector<G2> buckets(num_buckets, G2::identity());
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

        G2 running_sum = G2::identity();
        G2 bucket_sum = G2::identity();
        for (int i = num_buckets - 1; i > 0; --i) {
            running_sum = running_sum + buckets[i];
            bucket_sum = bucket_sum + running_sum;
        }
        res = res + bucket_sum;
    }

    return res;
}

bool G2::is_on_curve() const {
    if (is_infinity) return true;
    Fp2 ax, ay;
    to_affine(ax, ay);
    // y^2 = x^3 + 4(1+u)
    Fp2 x3 = ax * ax * ax;
    Fp2 b = Fp2(Fp(BigInt(4)), Fp(BigInt(4))); // 4(1+u) = 4 + 4u
    return ay * ay == x3 + b;
}

bool G2::is_in_subgroup() const {
    if (is_infinity) return true;
    G2 res = (*this) * FrParams::MODULUS;
    return res.is_infinity;
}

std::vector<uint8_t> G2::compress() const {
    std::vector<uint8_t> res(96, 0);
    if (is_infinity) {
        res[0] |= 0x40;
        return res;
    }
    Fp2 ax, ay;
    to_affine(ax, ay);
    
    BigInt x0 = ax.a.to_bigint();
    BigInt x1 = ax.b.to_bigint();
    
    for (size_t i = 0; i < 48; ++i) {
        res[47 - i] = (x1.words[i / 8] >> ((i % 8) * 8)) & 0xFF;
        res[95 - i] = (x0.words[i / 8] >> ((i % 8) * 8)) & 0xFF;
    }
    
    res[0] |= 0x80;
    
    // Sort bit for Fp2: lexicographical on (ay.b, ay.a)
    if (ay.b.to_bigint() > (FpParams::MODULUS - ay.b.to_bigint())) {
        res[0] |= 0x20;
    } else if (ay.b.to_bigint() == (BigInt(0)) && ay.a.to_bigint() > (FpParams::MODULUS - ay.a.to_bigint())) {
        res[0] |= 0x20;
    }
    
    return res;
}

G2 G2::decompress(const std::vector<uint8_t>& bytes) {
    if (bytes.size() != 96) throw std::invalid_argument("Invalid G2 compression size");
    if (bytes[0] & 0x40) return G2::identity();
    
    bool sort_bit = (bytes[0] & 0x20) != 0;
    std::vector<uint8_t> x1_bytes(bytes.begin(), bytes.begin() + 48);
    std::vector<uint8_t> x0_bytes(bytes.begin() + 48, bytes.end());
    x1_bytes[0] &= 0x1F;
    
    BigInt x0(0), x1(0);
    for (size_t i = 0; i < 48; ++i) {
        x1.words[i / 8] |= static_cast<uint64_t>(x1_bytes[47 - i]) << ((i % 8) * 8);
        x0.words[i / 8] |= static_cast<uint64_t>(x0_bytes[47 - i]) << ((i % 8) * 8);
    }
    
    Fp2 ax{Fp(x0), Fp(x1)};
    // y^2 = x^3 + 4(1+u)
    Fp2 x3 = ax * ax * ax;
    Fp2 b = Fp2(Fp(BigInt(4)), Fp(BigInt(4)));
    Fp2 y2 = x3 + b;
    
    Fp2 ay = y2.sqrt();
    if (ay * ay != y2) throw std::runtime_error("Point not on curve");
    
    // Sort bit for Fp2: lexicographical on (ay.b, ay.a)
    bool ay_bit = false;
    if (ay.b.to_bigint() > (FpParams::MODULUS - ay.b.to_bigint())) {
        ay_bit = true;
    } else if (ay.b.to_bigint() == (BigInt(0)) && ay.a.to_bigint() > (FpParams::MODULUS - ay.a.to_bigint())) {
        ay_bit = true;
    }
    
    if (ay_bit != sort_bit) {
        ay = Fp2(Fp(BigInt(0)) - ay.a, Fp(BigInt(0)) - ay.b);
    }
    
    return G2(ax, ay);
}

} // namespace zkp

#ifndef FP_HPP
#define FP_HPP

#include "bigint.hpp"

namespace zkp {

template <typename Params>
class FieldElement {
public:
    BigInt value; // Stored in Montgomery form: x * R mod p

    FieldElement() : value(0) {}
    FieldElement(const BigInt& val) {
        BigInt v = val;
        if (v >= Params::MODULUS) {
            v = v - Params::MODULUS;
        }
        
        // Use from_montgomery to create a raw element then multiply by R2
        FieldElement raw;
        raw.value = v;
        *this = raw.mul_raw(Params::R2);
    }

    // Direct initialization from Montgomery form
    static FieldElement from_montgomery(const BigInt& mont_val) {
        FieldElement res;
        res.value = mont_val;
        return res;
    }

    BigInt to_bigint() const {
        // x * R * R^-1 = x mod p
        return mont_reduce(value, BigInt(0));
    }

    bool operator==(const FieldElement& other) const { return value == other.value; }
    bool operator!=(const FieldElement& other) const { return value != other.value; }
    
    bool is_zero() const { return value.is_zero(); }

    FieldElement operator+(const FieldElement& other) const {
        BigInt sum = value + other.value;
        // The BigInt sum could overflow 384 bits. Wait, value < P. P < 2^384. 
        // P + P < 2^385, so we need to be careful with 384-bit wrap-around.
        // Actually, P is 381 bits for BLS12-381. 2^381 + 2^381 = 2^382, which fits in 384 bits safely.
        if (sum >= Params::MODULUS || sum < value) {
            sum = sum - Params::MODULUS;
        }
        return from_montgomery(sum);
    }

    FieldElement operator-(const FieldElement& other) const {
        BigInt diff;
        if (value < other.value) {
            // value - other + P
            BigInt tmp = value + Params::MODULUS;
            diff = tmp - other.value;
        } else {
            diff = value - other.value;
        }
        return from_montgomery(diff);
    }

    FieldElement operator*(const FieldElement& other) const {
        return mul_raw(other.value);
    }

    // Extended Euclidean Algorithm for inversion
    FieldElement inverse() const;

    // Square root for p = 3 mod 4
    FieldElement sqrt() const;

    FieldElement pow(const BigInt& exp) const {
        FieldElement res = FieldElement::from_montgomery(Params::R_MOD_P); // 1 in Mont form
        FieldElement base = *this;
        BigInt e = exp;

        while (!e.is_zero()) {
            if ((e.words[0] & 1) == 1) {
                res = res * base;
            }
            base = base * base;
            e = e >> 1;
        }
        return res;
    }

private:
    FieldElement mul_raw(const BigInt& other_val) const {
        auto [lower, upper] = value.mul_wide(other_val);
        BigInt reduced = mont_reduce(lower, upper);
        return from_montgomery(reduced);
    }

    static BigInt mont_reduce(const BigInt& lower, const BigInt& upper) {
        std::array<uint64_t, 12> res;
        for(size_t i=0; i<6; ++i) {
            res[i] = lower.words[i];
            res[i+6] = upper.words[i];
        }

        // CIOS reduction
        for (size_t i = 0; i < 6; ++i) {
            uint64_t m = res[i] * Params::INV;
            uint64_t carry = 0;
            for (size_t j = 0; j < 6; ++j) {
                __extension__ unsigned __int128 mul = (unsigned __int128)m * Params::MODULUS.words[j] + res[i + j] + carry;
                res[i + j] = static_cast<uint64_t>(mul);
                carry = static_cast<uint64_t>(mul >> 64);
            }
            
            // prop carry through high limbs
            size_t k = i + 6;
            while (carry > 0 && k < 12) {
                __extension__ unsigned __int128 add = (unsigned __int128)res[k] + carry;
                res[k] = static_cast<uint64_t>(add);
                carry = static_cast<uint64_t>(add >> 64);
                k++;
            }
        }

        BigInt R;
        for(size_t i=0; i<6; ++i) R.words[i] = res[i+6];
        
        if (R >= Params::MODULUS) {
            R = R - Params::MODULUS;
        }
        return R;
    }
};

struct FpParams {
    static const BigInt MODULUS;
    static const uint64_t INV;
    static const BigInt R2;
    static const BigInt R_MOD_P; // R mod P, which represents 1 in Montgomery form
};

struct FrParams {
    static const BigInt MODULUS;
    static const uint64_t INV;
    static const BigInt R2;
    static const BigInt R_MOD_P;
};

using Fp = FieldElement<FpParams>;
using Fr = FieldElement<FrParams>;

} // namespace zkp

#endif // FP_HPP

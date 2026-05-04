#include "fp.hpp"
#include <stdexcept>

namespace zkp {

// Fp
const BigInt FpParams::MODULUS(std::array<uint64_t, 6>{0xb9feffffffffaaab, 0x1eabfffeb153ffff, 0x6730d2a0f6b0f624, 0x64774b84f38512bf, 0x4b1ba7b6434bacd7, 0x1a0111ea397fe69a});
const uint64_t FpParams::INV = 0x89f3fffcfffcfffd;
const BigInt FpParams::R2(std::array<uint64_t, 6>{0xf4df1f341c341746, 0xa76e6a609d104f1, 0x8de5476c4c95b6d5, 0x67eb88a9939d83c0, 0x9a793e85b519952d, 0x11988fe592cae3aa});
const BigInt FpParams::R_MOD_P(std::array<uint64_t, 6>{0x760900000002fffd, 0xebf4000bc40c0002, 0x5f48985753c758ba, 0x77ce585370525745, 0x5c071a97a256ec6d, 0x15f65ec3fa80e493});

// Fr
const BigInt FrParams::MODULUS(std::array<uint64_t, 6>{0xffffffff00000001, 0x53bda402fffe5bfe, 0x3339d80809a1d805, 0x73eda753299d7d48, 0x0, 0x0});
const uint64_t FrParams::INV = 0xfffffffeffffffff;
const BigInt FrParams::R2(std::array<uint64_t, 6>{0xc62c1807439b73af, 0x1b3e0d188cf06990, 0x73d13c71c7b5f418, 0x6e2a5bb9c8db33e9, 0x0, 0x0});
const BigInt FrParams::R_MOD_P(std::array<uint64_t, 6>{0xcf2ab21bf81f712d, 0x9277efb8ac0a600d, 0x7abbe5687369510a, 0x2dbeaf1fd4843acb, 0x0, 0x0});


template <typename Params>
FieldElement<Params> FieldElement<Params>::inverse() const {
    if (is_zero()) {
        throw std::invalid_argument("Division by zero in finite field");
    }
    BigInt p_minus_2 = Params::MODULUS - BigInt(2);
    return pow(p_minus_2);
}

template <typename Params>
FieldElement<Params> FieldElement<Params>::sqrt() const {
    // For BLS12-381 Fp, p = 3 mod 4
    // sqrt(a) = a^((p+1)/4)
    BigInt p_plus_1 = Params::MODULUS + BigInt(1);
    BigInt exp = p_plus_1 / BigInt(4);
    return pow(exp);
}

template class FieldElement<FpParams>;
template class FieldElement<FrParams>;

} // namespace zkp


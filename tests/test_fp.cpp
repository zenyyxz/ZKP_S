#include "fp.hpp"
#include "fp2.hpp"
#include <iostream>
#include <cassert>

using namespace zkp;

void test_basic_arithmetic() {
    // 1 + 1 = 2
    Fr one(BigInt(1));
    Fr two = one + one;
    assert(two.to_bigint() == BigInt(2));

    // p - 1 + 1 = 0
    Fr p_minus_1 = Fr::from_montgomery(FrParams::MODULUS - FrParams::R_MOD_P);
    // Actually simpler:
    Fr zero(BigInt(0));
    Fr val(BigInt(100));
    assert(val - val == zero);
    
    Fr a(BigInt(12345));
    Fr b(BigInt(67890));
    Fr c = a * b;
    assert(c.to_bigint() == BigInt(12345ULL * 67890ULL));

    std::cout << "[OK] basic math" << std::endl;
}

void test_inversion() {
    Fr a(BigInt(123456789));
    Fr a_inv = a.inverse();
    Fr res = a * a_inv;
    assert(res.to_bigint() == BigInt(1));

    std::cout << "[OK] inversion" << std::endl;
}

void test_pow() {
    Fr a(BigInt(2));
    Fr b = a.pow(BigInt(10)); // 1024
    assert(b.to_bigint() == BigInt(1024));

    std::cout << "[OK] pow" << std::endl;
}

void test_fp_constants() {
    // 1 in montgomery should convert back to 1
    Fp one_fp = Fp::from_montgomery(FpParams::R_MOD_P);
    assert(one_fp.to_bigint() == BigInt(1));

    Fr one_fr = Fr::from_montgomery(FrParams::R_MOD_P);
    assert(one_fr.to_bigint() == BigInt(1));

    std::cout << "[OK] constants" << std::endl;
}

void test_fp2() {
    Fp2 one(Fp(BigInt(1)), Fp(BigInt(0)));
    Fp2 u(Fp(BigInt(0)), Fp(BigInt(1)));

    // (1 + u)^2 = 2u
    Fp2 a = one + u;
    Fp2 b = a * a;
    assert(b.a.to_bigint() == BigInt(0));
    assert(b.b.to_bigint() == BigInt(2));

    // (1 + u) * (1 - u) = 1 - u^2 = 2
    Fp2 c = one - u;
    Fp2 d = a * c;
    assert(d.a.to_bigint() == BigInt(2));
    assert(d.b.to_bigint() == BigInt(0));

    // inv
    Fp2 a_inv = a.inverse();
    Fp2 res = a * a_inv;
    assert(res.a.to_bigint() == BigInt(1));
    assert(res.b.to_bigint() == BigInt(0));

    std::cout << "[OK] fp2" << std::endl;
}

int main() {
    try {
        test_fp_constants();
        test_basic_arithmetic();
        test_inversion();
        test_pow();
        test_fp2();
        std::cout << "All finite field tests green" << std::endl;
    }
 catch (const std::exception& e) {
        std::cerr << "Test failed: " << e.what() << std::endl;
        return 1;
    }
    return 0;
}

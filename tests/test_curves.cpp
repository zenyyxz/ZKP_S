#include "g1.hpp"
#include "g2.hpp"
#include <iostream>
#include <cassert>

using namespace zkp;

bool is_on_curve_g1(const G1& p) {
    if (p.is_infinity) return true;
    Fp ax, ay;
    p.to_affine(ax, ay);
    return (ay * ay) == (ax * ax * ax + Fp(BigInt(4)));
}

bool is_on_curve_g2(const G2& p) {
    if (p.is_infinity) return true;
    Fp2 ax, ay;
    p.to_affine(ax, ay);
    // b = 4(1+u)
    Fp2 b(Fp(BigInt(4)), Fp(BigInt(4)));
    Fp2 y2 = ay * ay;
    Fp2 x3 = ax * ax * ax;
    Fp2 x3_b = x3 + b;
    if (y2 != x3_b) {
        std::cout << "ax.a: " << ax.a.to_bigint().to_hex() << std::endl;
        std::cout << "ax.b: " << ax.b.to_bigint().to_hex() << std::endl;
        std::cout << "ay.a: " << ay.a.to_bigint().to_hex() << std::endl;
        std::cout << "ay.b: " << ay.b.to_bigint().to_hex() << std::endl;
        std::cout << "y^2   : " << y2.a.to_bigint().to_hex() << " + " << y2.b.to_bigint().to_hex() << "u" << std::endl;
        std::cout << "x^3   : " << x3.a.to_bigint().to_hex() << " + " << x3.b.to_bigint().to_hex() << "u" << std::endl;
        std::cout << "x^3+b : " << x3_b.a.to_bigint().to_hex() << " + " << x3_b.b.to_bigint().to_hex() << "u" << std::endl;
    }
    return y2 == x3_b;
}

void test_g1() {
    Fp g1_x(BigInt("0x17f1d3a73197d7942695638c4fa9ac0fc3688c4f9774b905a14e3a3f171bac586c55e83ff97a1aeffb3af00adb22c6bb"));
    Fp g1_y(BigInt("0x08b3f481e3aaa0f1a09e30ed741d8ae4fcf5e095d5d00af600db18cb2c04b3edd03cc744a2888ae40caa232946c5e7e1"));
    G1 g1(g1_x, g1_y);
    assert(is_on_curve_g1(g1));

    // Test doubling
    G1 g1_2 = g1.double_point();
    G1 g1_plus_g1 = g1 + g1;
    assert(g1_2 == g1_plus_g1);

    // Test scalar multiplication
    G1 g1_3 = g1 * BigInt(3);
    G1 g1_2_plus_1 = g1_2 + g1;
    assert(g1_3 == g1_2_plus_1);

    // Test order (g1 * r = infinity)
    G1 g1_r = g1 * FrParams::MODULUS;
    assert(g1_r.is_infinity);

    std::cout << "[OK] g1 operations" << std::endl;
}

void test_g2() {
    Fp2 g2_x{
        Fp(BigInt("0x024aa2b2f08f0a91260805272dc51051c6e47ad4fa403b02b4510b647ae3d1770bac0326a805bbefd48056c8c121bdb8")),
        Fp(BigInt("0x13e02b6052719f607dacd3a088274f65596bd0d09920b61ab5da61bbdc7f5049334cf11213945d57e5ac7d055d042b7e"))
    };
    Fp2 g2_y{
        Fp(BigInt("0x0ce5d527727d6e118cc9cdc6da2e351aadfd9baa8cbdd3a76d429a695160d12c923ac9cc3baca289e193548608b82801")),
        Fp(BigInt("0x0606c4a02ea734cc32acd2b02bc28b99cb3e287e85a763af267492ab572e99ab3f370d275cec1da1aaa9075ff05f79be"))
    };
    G2 g2(g2_x, g2_y);
    
    assert(g2.is_on_curve());

    G2 g2_2 = g2.double_point();
    G2 g2_plus_g2 = g2 + g2;
    assert(g2_2 == g2_plus_g2);

    G2 g2_r = g2 * FrParams::MODULUS;
    assert(g2_r.is_infinity);

    std::cout << "[OK] g2 operations" << std::endl;
}

int main() {
    try {
        test_g1();
        test_g2();
        std::cout << "All curve tests green" << std::endl;
    } catch (const std::exception& e) {
        std::cerr << "Test failed: " << e.what() << std::endl;
        return 1;
    }
    return 0;
}

#include "pairing.hpp"
#include <iostream>
#include <cassert>

using namespace zkp;

void test_pairing_linearity() {
    Fp g1_x(BigInt("0x17f1d3a73197d7942695638c4fa9ac0fc3688c4f9774b905a14e3a3f171bac586c55e83ff97a1aeffb3af00adb22c6bb"));
    Fp g1_y(BigInt("0x08b3f481e3aaa0f1a09e30ed741d8ae4fcf5e095d5d00af600db18cb2c04b3edd03cc744a2888ae40caa232946c5e7e1"));
    G1 P(g1_x, g1_y);
    
    Fp2 g2_x(
        Fp(BigInt("0x024aa2b2f08f0a91260805272dc51051c6e47ad4fa403b02b4510b647ae3d1770bac0326a805bbefd48056c8c121bdb8")),
        Fp(BigInt("0x13e02b6052719f607dacd3a088274f65596bd0d09920b61ab5da61bbdc7f504933c87e38e945246520a0fd1ec8482a10"))
    );
    Fp2 g2_y(
        Fp(BigInt("0x0ce5d52f53f02e1256360817d5e5c06637b5f41589bdc36c66e7309fe45975311b391c79528b14f33919c4d2d2919d6d")),
        Fp(BigInt("0x0606c4a02ea734cc32acd2b02bc28b99cb3e287e85a763af267492ab572e99ab3f37005017e66e7493da048f1f502c31"))
    );
    G2 Q(g2_x, g2_y);

    BigInt a(2);
    G1 aP = P * a;
    G2 aQ = Q * a;

    Fp12 e1 = Pairing::ate_pairing(aP, Q);
    Fp12 e2 = Pairing::ate_pairing(P, aQ);
    
    if (e1 == e2) {
        std::cout << "[OK] pairing linearity" << std::endl;
    } else {
        std::cout << "[FAIL] pairing linearity" << std::endl;
    }
}

int main() {
    try {
        test_pairing_linearity();
    } catch (const std::exception& e) {
        std::cerr << "Test failed: " << e.what() << std::endl;
        return 1;
    }
    return 0;
}

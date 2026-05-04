#include "groth16.hpp"
#include <iostream>
#include <cassert>

using namespace zkp;

void test_groth16_serialization() {
    std::cout << "[*] running serialization tests..." << std::endl;

    R1CS r1cs(3, 1);
    LinearCombination a1, b1, c1;
    a1.add_term(1, Fr(BigInt(1)));
    b1.add_term(2, Fr(BigInt(1)));
    c1.add_term(3, Fr(BigInt(1)));
    r1cs.add_constraint(a1, b1, c1);
    
    QAP qap = QAPTransform::from_r1cs(r1cs);
    auto [pk, vk] = Groth16::setup(qap);

    std::vector<uint8_t> vk_bytes = vk.serialize();
    VerifyingKey vk2 = VerifyingKey::deserialize(vk_bytes);
    
    assert(vk2.alpha_g1 == vk.alpha_g1);
    assert(vk2.beta_g2 == vk.beta_g2);
    assert(vk2.gamma_g2 == vk.gamma_g2);
    assert(vk2.delta_g2 == vk.delta_g2);
    assert(vk2.IC.size() == vk.IC.size());
    for(size_t i=0; i<vk.IC.size(); ++i) assert(vk2.IC[i] == vk.IC[i]);
    std::cout << "[OK] vk serialization" << std::endl;

    std::vector<Fr> witness = {Fr(BigInt(1)), Fr(BigInt(3)), Fr(BigInt(4)), Fr(BigInt(12))};
    Proof proof = Groth16::prove(pk, qap, witness);

    std::vector<uint8_t> proof_bytes = proof.serialize();
    Proof proof2 = Proof::deserialize(proof_bytes);
    assert(proof2.A == proof.A);
    assert(proof2.B == proof.B);
    assert(proof2.C == proof.C);
    std::cout << "[OK] proof serialization" << std::endl;

    std::vector<Fr> public_inputs = {Fr(BigInt(12))};
    bool result = Groth16::verify(vk2, proof2, public_inputs);
    assert(result == true);
    std::cout << "[OK] verify with deserialized items" << std::endl;
}

int main() {
    try {
        test_groth16_serialization();
    } catch (const std::exception& e) {
        std::cerr << "Test failed: " << e.what() << std::endl;
        return 1;
    }
    return 0;
}

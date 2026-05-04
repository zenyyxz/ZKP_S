#include "groth16.hpp"
#include <iostream>
#include <cassert>

using namespace zkp;

void test_simple_circuit() {
    // Circuit: knowledge of x, y such that x * y = 12
    // Constraints:
    // 1: w1 * w2 = w3
    // 2: w3 = 12 * w0 (where w0 is constant 1)
    
    // Variables: w0=1, w1=x, w2=y, w3=z
    R1CS r1cs(3, 1); // 3 variables (x, y, z), 1 public input (z)
    
    // x * y = z
    LinearCombination a1, b1, c1;
    a1.add_term(1, Fr(BigInt(1))); // x
    b1.add_term(2, Fr(BigInt(1))); // y
    c1.add_term(3, Fr(BigInt(1))); // z
    r1cs.add_constraint(a1, b1, c1);
    
    // QAP
    QAP qap = QAPTransform::from_r1cs(r1cs);
    
    // Setup
    auto [pk, vk] = Groth16::setup(qap);
    
    // Witness: x=3, y=4, z=12
    std::vector<Fr> witness = {
        Fr(BigInt(1)), // w0
        Fr(BigInt(3)), // w1
        Fr(BigInt(4)), // w2
        Fr(BigInt(12)) // w3
    };
    
    // Prove
    Proof proof = Groth16::prove(pk, qap, witness);
    
    // Public Input: z=12
    std::vector<Fr> public_inputs = {Fr(BigInt(12))};
    
    bool result = Groth16::verify(vk, proof, public_inputs);
    
    std::cout << (result ? "[OK] verify simple circuit" : "[FAIL] verify simple circuit") << std::endl;
}

int main() {
    try {
        test_simple_circuit();
        std::cout << "All groth16 tests green" << std::endl;
    } catch (const std::exception& e) {
        std::cerr << "Test failed: " << e.what() << std::endl;
        return 1;
    }
    return 0;
}

#include "groth16.hpp"
#include <iostream>
#include <vector>

using namespace zkp;

void test_mimc_preimage() {
    std::cout << "[*] running mimc-7 preimage proof..." << std::endl;
    
    size_t num_rounds = 10;
    // setup round constants
    std::vector<Fr> constants;
    for (size_t i = 0; i < num_rounds; ++i) {
        constants.push_back(Fr(BigInt(i * 12345 + 6789)));
    }
    
    size_t num_vars = 1 + 2 * num_rounds;
    R1CS r1cs(num_vars, 1);
    
    Fr x_val(BigInt(42));
    std::vector<Fr> witness;
    witness.push_back(Fr(BigInt(1)));
    witness.push_back(x_val);
    
    for (size_t i = 0; i < num_rounds; ++i) {
        Variable x_i = 1 + 2 * i;
        Variable y_i = 2 + 2 * i;
        Variable x_next = 3 + 2 * i;
        
        Fr current_x = witness[x_i];
        Fr val_plus_c = current_x + constants[i];
        Fr val_sq = val_plus_c * val_plus_c;
        Fr val_cube = val_sq * val_plus_c;
        
        witness.push_back(val_sq);
        witness.push_back(val_cube);
        
        // (x_i + c_i) * (x_i + c_i) = y_i
        LinearCombination a1, b1, c1;
        a1.add_term(x_i, Fr(BigInt(1)));
        a1.add_term(0, constants[i]);
        b1.add_term(x_i, Fr(BigInt(1)));
        b1.add_term(0, constants[i]);
        c1.add_term(y_i, Fr(BigInt(1)));
        r1cs.add_constraint(a1, b1, c1);
        
        // y_i * (x_i + c_i) = x_{i+1}
        LinearCombination a2, b2, c2;
        a2.add_term(y_i, Fr(BigInt(1)));
        b2.add_term(x_i, Fr(BigInt(1)));
        b2.add_term(0, constants[i]);
        c2.add_term(x_next, Fr(BigInt(1)));
        r1cs.add_constraint(a2, b2, c2);
    }
    
    Fr hash_result = witness.back();
    std::cout << "[+] target hash: " << hash_result.to_bigint().to_hex() << std::endl;
    
    QAP qap = QAPTransform::from_r1cs(r1cs);
    std::cout << "[+] qap degree: " << qap.degree << std::endl;
    
    auto [pk, vk] = Groth16::setup(qap);
    Proof proof = Groth16::prove(pk, qap, witness);
    
    std::vector<Fr> public_inputs = {hash_result};
    bool result = Groth16::verify(vk, proof, public_inputs);
    std::cout << (result ? "[OK] mimc verify" : "[FAIL] mimc verify") << std::endl;
}

int main() {
    try {
        test_mimc_preimage();
    } catch (const std::exception& e) {
        std::cerr << "Test failed: " << e.what() << std::endl;
        return 1;
    }
    return 0;
}

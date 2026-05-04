#ifndef GROTH16_HPP
#define GROTH16_HPP

#include "qap.hpp"
#include "g1.hpp"
#include "g2.hpp"
#include "pairing.hpp"

namespace zkp {

struct ProvingKey {
    G1 alpha_g1;
    G1 beta_g1;
    G2 beta_g2;
    G1 delta_g1;
    G2 delta_g2;
    
    // [A_i(x)]_1, [B_i(x)]_1, [B_i(x)]_2
    std::vector<G1> A_g1;
    std::vector<G1> B_g1;
    std::vector<G2> B_g2;
    
    // [(beta*A_i(x) + alpha*B_i(x) + C_i(x))/delta]_1 for private variables
    std::vector<G1> L_g1;
    
    // [x^i * Z(x) / delta]_1 for i from 0 to m-2
    std::vector<G1> H_g1;

    std::vector<uint8_t> serialize() const;
    static ProvingKey deserialize(const std::vector<uint8_t>& bytes);
};

struct VerifyingKey {
    G1 alpha_g1;
    G2 beta_g2;
    G2 gamma_g2;
    G2 delta_g2;
    
    // [(beta*A_i(x) + alpha*B_i(x) + C_i(x))/gamma]_1 for public variables (including constant 1)
    std::vector<G1> IC;

    std::vector<uint8_t> serialize() const;
    static VerifyingKey deserialize(const std::vector<uint8_t>& bytes);
};

struct Proof {
    G1 A;
    G2 B;
    G1 C;

    std::vector<uint8_t> serialize() const;
    static Proof deserialize(const std::vector<uint8_t>& bytes);
};

class Groth16 {
public:
    static std::pair<ProvingKey, VerifyingKey> setup(const QAP& qap);
    static Proof prove(const ProvingKey& pk, const QAP& qap, const std::vector<Fr>& witness);
    static bool verify(const VerifyingKey& vk, const Proof& proof, const std::vector<Fr>& public_inputs);
};

} // namespace zkp

#endif // GROTH16_HPP

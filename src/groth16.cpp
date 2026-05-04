#include "groth16.hpp"
#include <random>

namespace zkp {

std::pair<ProvingKey, VerifyingKey> Groth16::setup(const QAP& qap) {
    // dummy setup for local dev - replace with MPC toxic waste for production
    Fr alpha(BigInt(123));
    Fr beta(BigInt(456));
    Fr gamma(BigInt(789));
    Fr delta(BigInt(101112));
    Fr x(BigInt(131415));
    
    // standard generators for BLS12-381
    Fp g1_x(BigInt("0x17f1d3a73197d7942695638c4fa9ac0fc3688c4f9774b905a14e3a3f171bac586c55e83ff97a1aeffb3af00adb22c6bb"));
    Fp g1_y(BigInt("0x08b3f481e3aaa0f1a09e30ed741d8ae4fcf5e095d5d00af600db18cb2c04b3edd03cc744a2888ae40caa232946c5e7e1"));
    G1 g1(g1_x, g1_y);
    
    Fp2 g2_x(
        Fp(BigInt("0x024aa2b2f08f0a91260805272dc51051c6e47ad4fa403b02b4510b647ae3d1770bac0326a805bbefd48056c8c121bdb8")),
        Fp(BigInt("0x13e02b6052719f607dacd3a088274f65596bd0d09920b61ab5da61bbdc7f5049334cf11213945d57e5ac7d055d042b7e"))
    );
    Fp2 g2_y(
        Fp(BigInt("0x0ce5d527727d6e118cc9cdc6da2e351aadfd9baa8cbdd3a76d429a695160d12c923ac9cc3baca289e193548608b82801")),
        Fp(BigInt("0x0606c4a02ea734cc32acd2b02bc28b99cb3e287e85a763af267492ab572e99ab3f370d275cec1da1aaa9075ff05f79be"))
    );
    G2 g2(g2_x, g2_y);

    ProvingKey pk;
    VerifyingKey vk;

    pk.alpha_g1 = g1 * alpha.to_bigint();
    pk.beta_g1 = g1 * beta.to_bigint();
    pk.beta_g2 = g2 * beta.to_bigint();
    pk.delta_g1 = g1 * delta.to_bigint();
    pk.delta_g2 = g2 * delta.to_bigint();
    
    vk.alpha_g1 = pk.alpha_g1;
    vk.beta_g2 = pk.beta_g2;
    vk.gamma_g2 = g2 * gamma.to_bigint();
    vk.delta_g2 = pk.delta_g2;

    // pre-evaluate powers of x to avoid recomputation in polynomial eval
    size_t m = qap.degree;
    std::vector<Fr> x_powers(m);
    Fr x_pow(BigInt(1));
    for(size_t i=0; i<m; ++i) {
        x_powers[i] = x_pow;
        x_pow = x_pow * x;
    }

    auto eval_poly = [&](const std::vector<Fr>& coeffs) {
        Fr res(BigInt(0));
        for(size_t i=0; i<coeffs.size(); ++i) {
            res = res + coeffs[i] * x_powers[i];
        }
        return res;
    };

    for(size_t i=0; i<=qap.num_variables; ++i) {
        Fr ai = eval_poly(qap.A[i]);
        Fr bi = eval_poly(qap.B[i]);
        Fr ci = eval_poly(qap.C[i]);
        
        pk.A_g1.push_back(g1 * ai.to_bigint());
        pk.B_g1.push_back(g1 * bi.to_bigint());
        pk.B_g2.push_back(g2 * bi.to_bigint());
        
        Fr L = (beta * ai + alpha * bi + ci) * delta.inverse();
        pk.L_g1.push_back(g1 * L.to_bigint());
        
        // Verifying Key IC (for public inputs)
        Fr ic = (beta * ai + alpha * bi + ci) * gamma.inverse();
        vk.IC.push_back(g1 * ic.to_bigint());
    }
    
    // H(x) terms: [x^i * Z(x) / delta]_1
    Fr zx = x.pow(BigInt(m)) - Fr(BigInt(1)); // Z(x) = x^m - 1
    Fr z_over_delta = zx * delta.inverse();
    for(size_t i=0; i<m-1; ++i) {
        Fr h = x_powers[i] * z_over_delta;
        pk.H_g1.push_back(g1 * h.to_bigint());
    }

    return {pk, vk};
}

Proof Groth16::prove(const ProvingKey& pk, const QAP& qap, const std::vector<Fr>& witness) {
    size_t m = qap.degree;
    
    // Compute A(x), B(x), C(x) evaluated at roots of unity
    std::vector<Fr> a_evals(m, Fr(BigInt(0)));
    std::vector<Fr> b_evals(m, Fr(BigInt(0)));
    std::vector<Fr> c_evals(m, Fr(BigInt(0)));
    
    for (size_t j = 0; j < m; ++j) {
        for (size_t i = 0; i < witness.size(); ++i) {
            // Evaluated values are coefficients of QAP polynomials in evaluation form (before iFFT)
            // Wait, our QAP structure stores coefficients. We need to evaluate them at roots of unity.
            // Actually, it's easier to work in evaluation form from the start.
        }
    }

    // Let's use a simpler approach: 
    // A(x) = sum(w_i * A_i(x))
    // we already have A_i(x) as polynomials.
    std::vector<Fr> Ax(m, Fr(BigInt(0))), Bx(m, Fr(BigInt(0))), Cx(m, Fr(BigInt(0)));
    for (size_t i = 0; i < witness.size(); ++i) {
        for (size_t j = 0; j < m; ++j) {
            Ax[j] = Ax[j] + qap.A[i][j] * witness[i];
            Bx[j] = Bx[j] + qap.B[i][j] * witness[i];
            Cx[j] = Cx[j] + qap.C[i][j] * witness[i];
        }
    }

    // Use a coset shift g = 7
    Fr g(BigInt(7));

    auto Ax_shifted = Ax;
    auto Bx_shifted = Bx;
    auto Cx_shifted = Cx;
    Fr g_pow(BigInt(1));
    for(size_t i=0; i<m; ++i) {
        Ax_shifted[i] = Ax_shifted[i] * g_pow;
        Bx_shifted[i] = Bx_shifted[i] * g_pow;
        Cx_shifted[i] = Cx_shifted[i] * g_pow;
        g_pow = g_pow * g;
    }
    
    FFT::fft(Ax_shifted, false);
    FFT::fft(Bx_shifted, false);
    FFT::fft(Cx_shifted, false);
    
    std::vector<Fr> h_eval(m);
    // Z(g*w^i) = (g*w^i)^m - 1 = g^m - 1
    Fr zm = g.pow(BigInt(m)) - Fr(BigInt(1));
    Fr zm_inv = zm.inverse();
    
    for(size_t i=0; i<m; ++i) {
        h_eval[i] = (Ax_shifted[i] * Bx_shifted[i] - Cx_shifted[i]) * zm_inv;
    }
    
    FFT::fft(h_eval, true);
    // Un-shift h_eval
    Fr g_inv = g.inverse();
    Fr g_inv_pow(BigInt(1));
    for(size_t i=0; i<m; ++i) {
        h_eval[i] = h_eval[i] * g_inv_pow;
        g_inv_pow = g_inv_pow * g_inv;
    }
    // h_eval now contains coefficients of h(x). It should have degree m-2.
    
    std::vector<BigInt> witness_scalars;
    for (const auto& w : witness) witness_scalars.push_back(w.to_bigint());

    G1 A = pk.alpha_g1 + G1::msm(pk.A_g1, witness_scalars);
    G2 B = pk.beta_g2 + G2::msm(pk.B_g2, witness_scalars);
    
    G1 C = G1::msm(pk.L_g1, witness_scalars);
    
    // Add H(x) terms
    std::vector<BigInt> h_scalars;
    for (size_t i = 0; i < m - 1; ++i) h_scalars.push_back(h_eval[i].to_bigint());
    C = C + G1::msm(pk.H_g1, h_scalars);
    
    return {A, B, C};
}

bool Groth16::verify(const VerifyingKey& vk, const Proof& proof, const std::vector<Fr>& public_inputs) {
    // Subgroup checks (Safety)
    if (!proof.A.is_in_subgroup() || !proof.B.is_in_subgroup() || !proof.C.is_in_subgroup()) {
        return false;
    }
    
    // e(A, B) == e(alpha, beta) * e(sum(w_i * IC_i), gamma) * e(C, delta)
    
    G1 sum_ic = vk.IC[0]; // Constant 1 term
    for(size_t i=0; i<public_inputs.size(); ++i) {
        sum_ic = sum_ic + vk.IC[i+1] * public_inputs[i].to_bigint();
    }
    
    Fp12 left = Pairing::ate_pairing(proof.A, proof.B);
    
    Fp12 right1 = Pairing::ate_pairing(vk.alpha_g1, vk.beta_g2);
    Fp12 right2 = Pairing::ate_pairing(sum_ic, vk.gamma_g2);
    Fp12 right3 = Pairing::ate_pairing(proof.C, vk.delta_g2);
    
    return left == (right1 * right2 * right3);
}

// Serialization helpers
static void append_bytes(std::vector<uint8_t>& res, const std::vector<uint8_t>& bytes) {
    res.insert(res.end(), bytes.begin(), bytes.end());
}

static void append_uint64(std::vector<uint8_t>& res, uint64_t val) {
    for (int i = 0; i < 8; ++i) res.push_back((val >> (i * 8)) & 0xFF);
}

static uint64_t read_uint64(const std::vector<uint8_t>& bytes, size_t& offset) {
    uint64_t res = 0;
    for (int i = 0; i < 8; ++i) res |= static_cast<uint64_t>(bytes[offset++]) << (i * 8);
    return res;
}

std::vector<uint8_t> Proof::serialize() const {
    std::vector<uint8_t> res;
    append_bytes(res, A.compress());
    append_bytes(res, B.compress());
    append_bytes(res, C.compress());
    return res;
}

Proof Proof::deserialize(const std::vector<uint8_t>& bytes) {
    if (bytes.size() != 48 + 96 + 48) throw std::invalid_argument("Invalid proof size");
    size_t offset = 0;
    Proof p;
    p.A = G1::decompress(std::vector<uint8_t>(bytes.begin() + offset, bytes.begin() + offset + 48)); offset += 48;
    p.B = G2::decompress(std::vector<uint8_t>(bytes.begin() + offset, bytes.begin() + offset + 96)); offset += 96;
    p.C = G1::decompress(std::vector<uint8_t>(bytes.begin() + offset, bytes.begin() + offset + 48));
    return p;
}

std::vector<uint8_t> VerifyingKey::serialize() const {
    std::vector<uint8_t> res;
    append_bytes(res, alpha_g1.compress());
    append_bytes(res, beta_g2.compress());
    append_bytes(res, gamma_g2.compress());
    append_bytes(res, delta_g2.compress());
    append_uint64(res, IC.size());
    for (const auto& g : IC) append_bytes(res, g.compress());
    return res;
}

VerifyingKey VerifyingKey::deserialize(const std::vector<uint8_t>& bytes) {
    size_t offset = 0;
    VerifyingKey vk;
    vk.alpha_g1 = G1::decompress(std::vector<uint8_t>(bytes.begin() + offset, bytes.begin() + offset + 48)); offset += 48;
    vk.beta_g2 = G2::decompress(std::vector<uint8_t>(bytes.begin() + offset, bytes.begin() + offset + 96)); offset += 96;
    vk.gamma_g2 = G2::decompress(std::vector<uint8_t>(bytes.begin() + offset, bytes.begin() + offset + 96)); offset += 96;
    vk.delta_g2 = G2::decompress(std::vector<uint8_t>(bytes.begin() + offset, bytes.begin() + offset + 96)); offset += 96;
    size_t ic_size = read_uint64(bytes, offset);
    for (size_t i = 0; i < ic_size; ++i) {
        vk.IC.push_back(G1::decompress(std::vector<uint8_t>(bytes.begin() + offset, bytes.begin() + offset + 48)));
        offset += 48;
    }
    return vk;
}

std::vector<uint8_t> ProvingKey::serialize() const {
    std::vector<uint8_t> res;
    append_bytes(res, alpha_g1.compress());
    append_bytes(res, beta_g1.compress());
    append_bytes(res, beta_g2.compress());
    append_bytes(res, delta_g1.compress());
    append_bytes(res, delta_g2.compress());
    
    auto append_vec_g1 = [&](const std::vector<G1>& v) {
        append_uint64(res, v.size());
        for (const auto& g : v) append_bytes(res, g.compress());
    };
    auto append_vec_g2 = [&](const std::vector<G2>& v) {
        append_uint64(res, v.size());
        for (const auto& g : v) append_bytes(res, g.compress());
    };
    
    append_vec_g1(A_g1);
    append_vec_g1(B_g1);
    append_vec_g2(B_g2);
    append_vec_g1(L_g1);
    append_vec_g1(H_g1);
    
    return res;
}

ProvingKey ProvingKey::deserialize(const std::vector<uint8_t>& bytes) {
    size_t offset = 0;
    ProvingKey pk;
    pk.alpha_g1 = G1::decompress(std::vector<uint8_t>(bytes.begin() + offset, bytes.begin() + offset + 48)); offset += 48;
    pk.beta_g1 = G1::decompress(std::vector<uint8_t>(bytes.begin() + offset, bytes.begin() + offset + 48)); offset += 48;
    pk.beta_g2 = G2::decompress(std::vector<uint8_t>(bytes.begin() + offset, bytes.begin() + offset + 96)); offset += 96;
    pk.delta_g1 = G1::decompress(std::vector<uint8_t>(bytes.begin() + offset, bytes.begin() + offset + 48)); offset += 48;
    pk.delta_g2 = G2::decompress(std::vector<uint8_t>(bytes.begin() + offset, bytes.begin() + offset + 96)); offset += 96;
    
    auto read_vec_g1 = [&](std::vector<G1>& v) {
        size_t size = read_uint64(bytes, offset);
        for (size_t i = 0; i < size; ++i) {
            v.push_back(G1::decompress(std::vector<uint8_t>(bytes.begin() + offset, bytes.begin() + offset + 48)));
            offset += 48;
        }
    };
    auto read_vec_g2 = [&](std::vector<G2>& v) {
        size_t size = read_uint64(bytes, offset);
        for (size_t i = 0; i < size; ++i) {
            v.push_back(G2::decompress(std::vector<uint8_t>(bytes.begin() + offset, bytes.begin() + offset + 96)));
            offset += 96;
        }
    };
    
    read_vec_g1(pk.A_g1);
    read_vec_g1(pk.B_g1);
    read_vec_g2(pk.B_g2);
    read_vec_g1(pk.L_g1);
    read_vec_g1(pk.H_g1);
    
    return pk;
}

} // namespace zkp

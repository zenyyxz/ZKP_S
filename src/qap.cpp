#include "qap.hpp"

namespace zkp {

QAP QAPTransform::from_r1cs(const R1CS& r1cs) {
    size_t n = r1cs.constraints.size();
    // Next power of 2
    size_t m = 1;
    while (m < n) m <<= 1;
    
    FFT::precompute_roots(m);

    QAP qap;
    qap.num_variables = r1cs.num_variables;
    qap.degree = m;
    qap.A.resize(r1cs.num_variables + 1, std::vector<Fr>(m, Fr(BigInt(0))));
    qap.B.resize(r1cs.num_variables + 1, std::vector<Fr>(m, Fr(BigInt(0))));
    qap.C.resize(r1cs.num_variables + 1, std::vector<Fr>(m, Fr(BigInt(0))));
    
    // For each variable i, evaluate A_i(x) at each constraint point x = w^j
    for (size_t j = 0; j < n; ++j) {
        for (auto const& [var, coeff] : r1cs.constraints[j].A.terms) {
            qap.A[var][j] = coeff;
        }
        for (auto const& [var, coeff] : r1cs.constraints[j].B.terms) {
            qap.B[var][j] = coeff;
        }
        for (auto const& [var, coeff] : r1cs.constraints[j].C.terms) {
            qap.C[var][j] = coeff;
        }
    }
    
    // Use iFFT to interpolate the polynomials
    for (size_t i = 0; i <= r1cs.num_variables; ++i) {
        FFT::fft(qap.A[i], true);
        FFT::fft(qap.B[i], true);
        FFT::fft(qap.C[i], true);
    }
    
    return qap;
}

} // namespace zkp

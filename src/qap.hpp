#ifndef QAP_HPP
#define QAP_HPP

#include "r1cs.hpp"
#include "fft.hpp"

namespace zkp {

struct QAP {
    size_t num_variables;
    size_t degree;
    // Each polynomial is represented by its coefficients
    std::vector<std::vector<Fr>> A, B, C;
    
    // The target polynomial Z(x) = (x - w^0)(x - w^1)...(x - w^{n-1})
    // Z(x) = x^n - 1 for roots of unity
};

class QAPTransform {
public:
    static QAP from_r1cs(const R1CS& r1cs);
};

} // namespace zkp

#endif // QAP_HPP

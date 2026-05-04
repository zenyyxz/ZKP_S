#include "fp2.hpp"

namespace zkp {

// Square root in Fp2 = Fp[u] / (u^2 + 1)
// Using the algorithm for p = 3 mod 4
Fp2 Fp2::sqrt() const {
    if (is_zero()) return Fp2();

    // Algorithm from "Square roots in finite fields" by Adj and Rodriguez-Henriquez
    // For BLS12-381, p = 3 mod 4.
    // Let alpha = a + bu. We want x + yu such that (x + yu)^2 = a + bu.
    // x^2 - y^2 = a
    // 2xy = b
    
    // norm = sqrt(a^2 + b^2) in Fp
    Fp norm = (a * a + b * b).sqrt();
    
    // x = sqrt((a + norm) / 2)
    Fp two_inv = Fp(BigInt(2)).inverse();
    Fp x = ((a + norm) * two_inv).sqrt();
    
    // Check if x is indeed a square root
    // If not, try norm = -sqrt(a^2+b^2)
    if (x * x != (a + norm) * two_inv) {
        x = ((a - norm) * two_inv).sqrt();
    }
    
    Fp y = b * (x * Fp(BigInt(2))).inverse();
    
    return Fp2(x, y);
}

} // namespace zkp

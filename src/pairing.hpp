#ifndef PAIRING_HPP
#define PAIRING_HPP

#include "g1.hpp"
#include "g2.hpp"
#include "fp12.hpp"

namespace zkp {

class Pairing {
public:
    static Fp12 ate_pairing(const G1& P, const G2& Q);
    
private:
    static Fp12 miller_loop(const G1& P, const G2& Q);
    static Fp12 final_exponentiation(const Fp12& f);
    
    // Line function for Miller loop
    struct LineResult {
        Fp12 f;
        G2 next_Q;
    };
    
    // helper for Miller loop
    static Fp12 line_fn(const G2& T, const G2& Q, const G1& P);
};

} // namespace zkp

#endif // PAIRING_HPP

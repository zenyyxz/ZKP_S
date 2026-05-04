#ifndef R1CS_HPP
#define R1CS_HPP

#include "fp.hpp"
#include <vector>
#include <map>

namespace zkp {

// A variable index. 0 is the constant 1.
using Variable = size_t;

// A linear combination: sum(coeff_i * var_i)
class LinearCombination {
public:
    std::map<Variable, Fr> terms;

    void add_term(Variable var, const Fr& coeff) {
        if (terms.count(var)) {
            terms[var] = terms[var] + coeff;
        } else {
            terms[var] = coeff;
        }
    }
};

// A constraint: A * B = C
struct Constraint {
    LinearCombination A, B, C;
};

class R1CS {
public:
    size_t num_variables;
    size_t num_public_inputs;
    std::vector<Constraint> constraints;

    R1CS(size_t _vars, size_t _public) : num_variables(_vars), num_public_inputs(_public) {}

    void add_constraint(const LinearCombination& a, const LinearCombination& b, const LinearCombination& c) {
        constraints.push_back({a, b, c});
    }
};

} // namespace zkp

#endif // R1CS_HPP

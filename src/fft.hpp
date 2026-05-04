#ifndef FFT_HPP
#define FFT_HPP

#include "fp.hpp"
#include <vector>

namespace zkp {

class FFT {
public:
    // Radix-2 FFT
    // n must be a power of 2
    static void fft(std::vector<Fr>& a, bool invert);
    
    // Get a root of unity of order n
    static Fr get_root_of_unity(size_t n);

    // Precompute roots of unity for a given maximum n
    static void precompute_roots(size_t max_n);

private:
    static std::vector<Fr> precomputed_roots;
    static size_t precomputed_n;
};

} // namespace zkp

#endif // FFT_HPP

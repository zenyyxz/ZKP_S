#include "fft.hpp"
#include <algorithm>
#include <cmath>

namespace zkp {

// 2^32-th root of unity for BLS12-381 Fr
const Fr ROOT_OF_UNITY_2_32(BigInt("0x16a2a19edfe81f20d09b681922c813b4b63683508c2280b93829971f439f0d2b"));

Fr FFT::get_root_of_unity(size_t n) {
    // Check if n is a power of 2 and <= 2^32
    if ((n & (n - 1)) != 0 || n > (1ULL << 32)) {
        throw std::invalid_argument("n must be a power of 2 and <= 2^32");
    }
    
    Fr res = ROOT_OF_UNITY_2_32;
    size_t current_n = 1ULL << 32;
    while (current_n > n) {
        res = res * res;
        current_n >>= 1;
    }
    return res;
}

std::vector<Fr> FFT::precomputed_roots;
size_t FFT::precomputed_n = 0;

void FFT::precompute_roots(size_t max_n) {
    if ((max_n & (max_n - 1)) != 0) {
        throw std::invalid_argument("max_n must be a power of 2");
    }
    if (precomputed_n >= max_n) return;

    precomputed_roots.resize(max_n);
    precomputed_n = max_n;
    Fr root = get_root_of_unity(max_n);
    Fr current(BigInt(1));
    for (size_t i = 0; i < max_n; ++i) {
        precomputed_roots[i] = current;
        current = current * root;
    }
}

void FFT::fft(std::vector<Fr>& a, bool invert) {
    size_t n = a.size();
    if (n <= 1) return;

    // Bit-reversal permutation
    for (size_t i = 1, j = 0; i < n; i++) {
        size_t bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) std::swap(a[i], a[j]);
    }

    for (size_t len = 2; len <= n; len <<= 1) {
        Fr wlen = get_root_of_unity(len);
        if (invert) wlen = wlen.inverse();
        
        for (size_t i = 0; i < n; i += len) {
            for (size_t j = 0; j < len / 2; j++) {
                Fr w;
                if (!invert && precomputed_n >= n) {
                    w = precomputed_roots[j * (precomputed_n / len)];
                } else {
                    // Fallback to iterative if not precomputed or if invert
                    // (We could also precompute inverse roots, but for now this is fine)
                    static Fr w_cache;
                    if (j == 0) w_cache = Fr(BigInt(1));
                    w = w_cache;
                    w_cache = w_cache * wlen;
                }

                Fr u = a[i + j];
                Fr v = a[i + j + len / 2] * w;
                a[i + j] = u + v;
                a[i + j + len / 2] = u - v;
            }
        }
    }

    if (invert) {
        Fr n_inv = Fr(BigInt(n)).inverse();
        for (Fr& x : a) x = x * n_inv;
    }
}

} // namespace zkp

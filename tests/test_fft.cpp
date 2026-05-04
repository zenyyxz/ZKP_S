#include "fft.hpp"
#include <iostream>
#include <cassert>
#include <vector>

using namespace zkp;

void test_fft_ifft() {
    size_t n = 8;
    std::vector<Fr> a(n);
    for (size_t i = 0; i < n; ++i) {
        a[i] = Fr(BigInt(i + 1));
    }

    std::vector<Fr> b = a;
    FFT::fft(b, false);
    FFT::fft(b, true);

    for (size_t i = 0; i < n; ++i) {
        assert(a[i] == b[i]);
    }
    std::cout << "[OK] fft/ifft" << std::endl;
}

void test_convolution() {
    // Polynomial multiplication: (1 + 2x + 3x^2) * (4 + 5x + 6x^2)
    // Expected: 4 + 13x + 28x^2 + 27x^3 + 18x^4
    
    size_t n = 8; // Next power of 2
    std::vector<Fr> a(n, Fr(BigInt(0)));
    std::vector<Fr> b(n, Fr(BigInt(0)));
    
    a[0] = Fr(BigInt(1)); a[1] = Fr(BigInt(2)); a[2] = Fr(BigInt(3));
    b[0] = Fr(BigInt(4)); b[1] = Fr(BigInt(5)); b[2] = Fr(BigInt(6));
    
    FFT::fft(a, false);
    FFT::fft(b, false);
    
    std::vector<Fr> c(n);
    for(size_t i=0; i<n; ++i) c[i] = a[i] * b[i];
    
    FFT::fft(c, true);
    
    // a * b = [1*3, 1*4 + 2*3, 2*4, 0] = [3, 10, 8, 0]
    assert(c[0].to_bigint() == BigInt(4));
    assert(c[1].to_bigint() == BigInt(13));
    assert(c[2].to_bigint() == BigInt(28));
    assert(c[3].to_bigint() == BigInt(27));
    assert(c[4].to_bigint() == BigInt(18));

    std::cout << "[OK] convolution" << std::endl;
}

int main() {
    try {
        test_fft_ifft();
        test_convolution();
        std::cout << "All fft tests green" << std::endl;
    } catch (const std::exception& e) {
        std::cerr << "Test failed: " << e.what() << std::endl;
        return 1;
    }
    return 0;
}

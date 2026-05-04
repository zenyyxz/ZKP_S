#include "bigint.hpp"
#include <iostream>
#include <cassert>

using namespace zkp;

void test_constructors_and_hex() {
    BigInt a(42);
    assert(a.words[0] == 42);
    for (size_t i = 1; i < 6; ++i) assert(a.words[i] == 0);

    BigInt b("0x1234567890abcdef");
    assert(b.words[0] == 0x1234567890abcdef);
    assert(b.words[1] == 0);
    
    BigInt c("0xffffffffffffffff0000000000000001");
    assert(c.words[0] == 1);
    assert(c.words[1] == 0xffffffffffffffff);

    BigInt d("1234");
    assert(d.words[0] == 0x1234);

    // Test very long string
    BigInt e("0x111111111111111122222222222222223333333333333333444444444444444455555555555555556666666666666666");
    assert(e.words[5] == 0x1111111111111111ULL);
    assert(e.words[0] == 0x6666666666666666ULL);

    std::cout << "[OK] constructors/hex" << std::endl;
}

void test_comparisons() {
    BigInt a(100);
    BigInt b(200);
    BigInt c(100);
    BigInt d("0x10000000000000000"); // 1 << 64

    assert(a == c);
    assert(a != b);
    assert(a < b);
    assert(a <= c);
    assert(b > a);
    assert(b >= c);
    assert(d > a);

    std::cout << "[OK] comparisons" << std::endl;
}

void test_addition() {
    BigInt a(0xffffffffffffffff);
    BigInt b(1);
    BigInt c = a + b;
    assert(c.words[0] == 0);
    assert(c.words[1] == 1);

    BigInt max_val("0xffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffff");
    BigInt overflow = max_val + BigInt(1);
    assert(overflow.is_zero());

    std::cout << "[OK] addition" << std::endl;
}

void test_subtraction() {
    BigInt a(0);
    a.words[1] = 1; // 1 << 64
    BigInt b(1);
    BigInt c = a - b;
    
    assert(c.words[0] == 0xffffffffffffffff);
    assert(c.words[1] == 0);

    std::cout << "[OK] subtraction" << std::endl;
}

void test_multiplication() {
    BigInt a(0xffffffffffffffff);
    BigInt b(0xffffffffffffffff);
    auto [lower, upper] = a.mul_wide(b);
    
    // (2^64 - 1)^2 = 2^128 - 2*2^64 + 1
    assert(lower.words[0] == 1);
    assert(lower.words[1] == 0xfffffffffffffffe);
    assert(lower.words[2] == 0);
    assert(upper.is_zero());

    std::cout << "[OK] multiplication" << std::endl;
}

void test_shifts() {
    BigInt a(1);
    BigInt b = a << 64;
    assert(b.words[0] == 0);
    assert(b.words[1] == 1);

    BigInt c = b >> 64;
    assert(c.words[0] == 1);
    assert(c.words[1] == 0);

    BigInt d("0x123456789abcdef0123456789abcdef0");
    BigInt e = d << 4;
    // e should be 0x123456789abcdef0123456789abcdef00, padded to 96 chars (excluding 0x)
    std::string expected = "0x000000000000000000000000000000000000000000000000000000000000000123456789abcdef0123456789abcdef00";
    assert(e.to_hex() == expected);

    BigInt f = e >> 4;
    assert(f == d);

    std::cout << "[OK] bit shifts" << std::endl;
}

int main() {
    try {
        test_constructors_and_hex();
        test_comparisons();
        test_addition();
        test_subtraction();
        test_multiplication();
        test_shifts();
        std::cout << "All bigint tests green" << std::endl;
    } catch (const std::exception& e) {
        std::cerr << "Test failed with exception: " << e.what() << std::endl;
        return 1;
    }
    return 0;
}

#ifndef BIGINT_HPP
#define BIGINT_HPP

#include <cstdint>
#include <array>
#include <string>
#include <iostream>

namespace zkp {

// A 384-bit unsigned integer represented as 6x 64-bit words.
// Stored in little-endian order (words[0] is the least significant word).
class BigInt {
public:
    static constexpr size_t NUM_WORDS = 6;
    std::array<uint64_t, NUM_WORDS> words;

    // Constructors
    BigInt();
    BigInt(uint64_t val);
    BigInt(const std::array<uint64_t, NUM_WORDS>& w);
    BigInt(const std::string& hex_str);

    // Equality
    bool operator==(const BigInt& other) const;
    bool operator!=(const BigInt& other) const;

    // Comparisons
    bool operator<(const BigInt& other) const;
    bool operator<=(const BigInt& other) const;
    bool operator>(const BigInt& other) const;
    bool operator>=(const BigInt& other) const;

    // Arithmetic
    BigInt operator+(const BigInt& other) const;
    BigInt operator-(const BigInt& other) const;
    BigInt operator*(const BigInt& other) const;
    BigInt operator/(const BigInt& other) const;
    BigInt pow(uint64_t exp) const;
    
    // Returns {lower 384 bits, upper 384 bits}
    std::pair<BigInt, BigInt> mul_wide(const BigInt& other) const;

    // Shifting
    BigInt operator<<(size_t shift) const;
    BigInt operator>>(size_t shift) const;

    // Bitwise
    BigInt operator&(const BigInt& other) const;
    BigInt operator|(const BigInt& other) const;
    BigInt operator^(const BigInt& other) const;

    // Helper for debugging
    std::string to_hex() const;
    void print() const;
    
    // Check if zero
    bool is_zero() const;
};

} // namespace zkp

#endif // BIGINT_HPP

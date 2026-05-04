#include "bigint.hpp"
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <algorithm>

namespace zkp {

BigInt::BigInt() {
    words.fill(0);
}

BigInt::BigInt(uint64_t val) {
    words.fill(0);
    words[0] = val;
}

BigInt::BigInt(const std::array<uint64_t, NUM_WORDS>& w) : words(w) {}

BigInt::BigInt(const std::string& hex_str) {
    words.fill(0);
    std::string s = hex_str;
    if (s.rfind("0x", 0) == 0 || s.rfind("0X", 0) == 0) {
        s = s.substr(2);
    }
    
    // Check length
    if (s.length() > NUM_WORDS * 16) {
        throw std::invalid_argument("Hex string too long for 384-bit integer");
    }

    // Pad with leading zeros to make it a multiple of 16 characters
    if (s.length() < NUM_WORDS * 16) {
        s = std::string(NUM_WORDS * 16 - s.length(), '0') + s;
    }

    for (size_t i = 0; i < NUM_WORDS; ++i) {
        // Read 16 characters (64 bits) at a time, from right to left
        std::string chunk = s.substr(s.length() - (i + 1) * 16, 16);
        words[i] = std::stoull(chunk, nullptr, 16);
    }
}

bool BigInt::operator==(const BigInt& other) const {
    return words == other.words;
}

bool BigInt::operator!=(const BigInt& other) const {
    return !(*this == other);
}

bool BigInt::operator<(const BigInt& other) const {
    for (int i = NUM_WORDS - 1; i >= 0; --i) {
        if (words[i] < other.words[i]) return true;
        if (words[i] > other.words[i]) return false;
    }
    return false;
}

bool BigInt::operator<=(const BigInt& other) const {
    return *this < other || *this == other;
}

bool BigInt::operator>(const BigInt& other) const {
    return !(*this <= other);
}

bool BigInt::operator>=(const BigInt& other) const {
    return !(*this < other);
}

BigInt BigInt::operator+(const BigInt& other) const {
    BigInt result;
    uint64_t carry = 0;
    for (size_t i = 0; i < NUM_WORDS; ++i) {
        uint64_t sum = words[i] + other.words[i] + carry;
        // standard carry logic for little-endian limbs
        carry = (sum < words[i]) || (sum == words[i] && carry);
        result.words[i] = sum;
    }
    return result;
}

BigInt BigInt::operator-(const BigInt& other) const {
    BigInt result;
    uint64_t borrow = 0;
    for (size_t i = 0; i < NUM_WORDS; ++i) {
        uint64_t diff = words[i] - other.words[i] - borrow;
        // standard borrow logic
        borrow = (words[i] < other.words[i]) || (words[i] == other.words[i] && borrow);
        result.words[i] = diff;
    }
    return result;
}

std::pair<BigInt, BigInt> BigInt::mul_wide(const BigInt& other) const {
    std::array<uint64_t, NUM_WORDS * 2> res;
    res.fill(0);

    // limb-by-limb multiplication with __int128 as a temp accumulator
    for (size_t i = 0; i < NUM_WORDS; ++i) {
        uint64_t carry = 0;
        for (size_t j = 0; j < NUM_WORDS; ++j) {
            __extension__ unsigned __int128 mul = (unsigned __int128)words[i] * other.words[j] + res[i + j] + carry;
            res[i + j] = static_cast<uint64_t>(mul);
            carry = static_cast<uint64_t>(mul >> 64);
        }
        res[i + NUM_WORDS] = carry;
    }

    BigInt lower, upper;
    for (size_t i = 0; i < NUM_WORDS; ++i) {
        lower.words[i] = res[i];
        upper.words[i] = res[i + NUM_WORDS];
    }
    return {lower, upper};
}

BigInt BigInt::operator*(const BigInt& other) const {
    auto [lower, upper] = mul_wide(other);
    return lower;
}

BigInt BigInt::operator/(const BigInt& other) const {
    if (other.is_zero()) throw std::runtime_error("Division by zero");
    BigInt quotient(0);
    BigInt remainder(0);
    for (int i = 383; i >= 0; --i) {
        remainder = remainder << 1;
        if ((words[i / 64] >> (i % 64)) & 1) {
            remainder.words[0] |= 1;
        }
        if (remainder >= other) {
            remainder = remainder - other;
            quotient.words[i / 64] |= (1ULL << (i % 64));
        }
    }
    return quotient;
}

BigInt BigInt::operator<<(size_t shift) const {
    if (shift == 0) return *this;
    if (shift >= 384) return BigInt();

    BigInt result;
    size_t word_shift = shift / 64;
    size_t bit_shift = shift % 64;

    for (size_t i = word_shift; i < NUM_WORDS; ++i) {
        result.words[i] = words[i - word_shift] << bit_shift;
        if (bit_shift > 0 && (i - word_shift) > 0) {
            result.words[i] |= words[i - word_shift - 1] >> (64 - bit_shift);
        }
    }
    return result;
}

BigInt BigInt::operator>>(size_t shift) const {
    if (shift == 0) return *this;
    if (shift >= 384) return BigInt();

    BigInt result;
    size_t word_shift = shift / 64;
    size_t bit_shift = shift % 64;

    for (size_t i = 0; i < NUM_WORDS - word_shift; ++i) {
        result.words[i] = words[i + word_shift] >> bit_shift;
        if (bit_shift > 0 && (i + word_shift + 1) < NUM_WORDS) {
            result.words[i] |= words[i + word_shift + 1] << (64 - bit_shift);
        }
    }
    return result;
}

BigInt BigInt::operator&(const BigInt& other) const {
    BigInt res;
    for (size_t i = 0; i < NUM_WORDS; ++i) res.words[i] = words[i] & other.words[i];
    return res;
}

BigInt BigInt::operator|(const BigInt& other) const {
    BigInt res;
    for (size_t i = 0; i < NUM_WORDS; ++i) res.words[i] = words[i] | other.words[i];
    return res;
}

BigInt BigInt::operator^(const BigInt& other) const {
    BigInt res;
    for (size_t i = 0; i < NUM_WORDS; ++i) res.words[i] = words[i] ^ other.words[i];
    return res;
}

bool BigInt::is_zero() const {
    for (uint64_t w : words) {
        if (w != 0) return false;
    }
    return true;
}

std::string BigInt::to_hex() const {
    std::ostringstream oss;
    oss << "0x";
    for (int i = NUM_WORDS - 1; i >= 0; --i) {
        oss << std::setfill('0') << std::setw(16) << std::hex << words[i];
    }
    return oss.str();
}

BigInt BigInt::pow(uint64_t exp) const {
    BigInt res(1);
    BigInt base = *this;
    while (exp > 0) {
        if (exp & 1) res = res * base;
        base = base * base;
        exp >>= 1;
    }
    return res;
}

void BigInt::print() const {
    std::cout << to_hex() << std::endl;
}

} // namespace zkp

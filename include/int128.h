#ifndef INT128_PRECISION
#define INT128_PRECISION

/**
* @file int128.h
* @brief 128-bit signed integer class using two's complement representation
*/
/*
 *******************************************************************************
 *
 *
 *                       Copyright (c) 2025-2026
 *                       Henrik Vestermark
 *                       Denmark
 *
 *                       All Rights Reserved
 *
 *   This source file is subject to the terms and conditions of the
 *   Henrik Vestermark License Agreement which restricts the manner
 *   in which it may be used.
 *   Mail: hve@hvks.com
 *
 *******************************************************************************
*/

/*
 *******************************************************************************
 *
 *
 * Module name     :   int128.h
 * Module ID Nbr   :
 * Description     :   A 128bit signed integer class
 * --------------------------------------------------------------------------
 * Change Record   :
 *
 * Version	Author/Date		Description of changes
 * -------  ---------------	----------------------
 * 01.01	HVE/15-Jul-2025	Initial release
 * 01.02    HVE/18-JUL-2025 COnverted to be using two's complement representation
 * 01.03    HVE/20-Jul-2025 Added narrow_cast() template function to allow casting to smaller integral types
 * 01.04    HVE/09-Aug-2025 add numeric_limits<int128> support and henerally clean up of the code
 * 01.05    HVE/19-Nov-2026 Fixed operator< (and >, <=, >=), which gave the wrong answer when both operands were negative.
 *                          Fixed operator>> for negative values (shift 0 below -2^64 and shifts 65..127).
 *                          Fixed the binary gcd loop (it could loop about a/b times).
 *                          The constructors from char, short, int, long, long long and their unsigned versions are one
 *                          template, so the header also compiles where long is int64_t (Linux, macOS).
 *                          int128(int64_t) no longer negates the argument (undefined for INT64_MIN).
 *                          Conversion to double and float is correctly rounded (through uint128).
 * End of Change Record
 * --------------------------------------------------------------------------
*/

/* define version string */
[[maybe_unused]] static char _VINT128_[] = "@(#)int128.h 01.05 -- Copyright (C) Henrik Vestermark";

#include <iostream>
#include <iomanip>
#include <stdexcept>
#include <cstdint>
#include <string>
#include <sstream>
#include <type_traits>
#include "uint128.h"

/// @brief Signed 128-bit integer class implemented using two's complement.
class int128 {
private:
    uint128 value; ///< Two's complement representation

    /// @brief Negate a uint128 two's complement number.
    /// @param x Operand to negate.
    /// @return Two's complement negation (~x + 1).
    static uint128 negate(const uint128& x) {
        return (~x) + uint128(1);
    }

    /// @brief int128 from any integral type through int64_t or uint64_t.
    template <typename T>
    static constexpr int128 from_integral(T v) {
        if constexpr (std::is_signed_v<T>) return int128(int64_t(v));
        else return int128(uint64_t(v));
    }

public:
    /// @brief Default constructor initializes to 0.
    explicit constexpr int128() : value(0) {}

    /// @brief Constructor from int64_t (sign extended to 128 bits).
    constexpr int128(int64_t v) : value(v < 0 ? ~uint64_t(0) : uint64_t(0), uint64_t(v)) {}

    /// @brief Constructor from uint64_t.
    explicit constexpr int128(uint64_t v) : value(v) {}

    /// @brief Constructor from the other integral types: char, short, int, long, long long and their unsigned versions.
    /// @details One template instead of a constructor per type: long is the same type as int64_t on Linux and macOS,
    ///          and long long is on Windows, so separate constructors would be duplicates on one of them.
    template <typename T, std::enable_if_t<std::is_integral_v<T> && !std::is_same_v<T, int64_t> && !std::is_same_v<T, uint64_t>, int> = 0>
    explicit constexpr int128(T v) : int128(from_integral(v)) {}

    /// @brief Constructor from internal raw uint128.
    explicit constexpr int128(const uint128& raw) : value(raw) {}

    /// @brief Copy constructor.
    int128(const int128& other) = default;

    /// @brief Narrow the lower 64 bits of the 128-bit value to a smaller integral type.
    /// @tparam T The target integral type to convert to (e.g., uint32_t, unsigned long).
    /// @return The lower portion of the 128-bit value as type T.
    /// @note This conversion discards the upper 64 bits and does not perform range checks.
    /// @warning If the value in the upper 64 bits is nonzero, this will silently truncate.
    /// @throws static_assert if T is not an integral type.
    template <typename T>
    T narrow_cast() const {
        static_assert(std::is_integral<T>::value, "Can only narrow to integral types");
        return static_cast<T>(value.low());
    }

    /// @brief Explicit conversion to short.
    /// @return Lower 16 bits as short.
    explicit operator short() const { return narrow_cast<short>(); }

    /// @brief Explicit conversion to char.
    /// @return Lower 8 bits as char.
    explicit operator char() const { return narrow_cast<char>(); }

    /// @brief Explicit conversion to int.
    /// @return The lower 32 bits of the 128-bit value as an int.
    explicit operator int() const { return narrow_cast<int>(); }

    /// @brief Explicit conversion to long.
    /// @return The lower bits of the 128-bit value as an long.
    /// @note On most platforms, this is 32-bit (Windows) or 64-bit (Linux/macOS).
    explicit operator long() const { return narrow_cast<long>(); }

    /// @brief Explicit conversion to long long.
    /// @return The lower 64 bits of the 128-bit value as an unsigned long long.
    explicit operator long long() const { return narrow_cast<long long>(); }

	explicit operator uint128() const{ return value; }

    /// @brief Convert to float (explicit).
    /// @return The value rounded to nearest float (ties to even).
    explicit operator float() const {
        const float mag = (is_negative() ? negate(value) : value).to_float();
        return is_negative() ? -mag : mag;
    }

    /// @brief Convert to double (explicit).
    /// @return The value rounded to nearest double (ties to even).
    explicit operator double() const { return to_double(); }

    /// @brief Convert to double internally.
    /// @return The double approximation of the int128 value.
    double to_double() const {
        double mag = static_cast<double>(is_negative() ? (~value + uint128(1)) : value);
        return is_negative() ? -mag : mag;
    }


    /// @brief Assignment operator.
    int128& operator=(const int128& other) = default;

    /// @brief Unary minus operator.
    int128 operator-() const {
        return int128(negate(value));
    }

    /// @brief Unary plus operator.
    int128 operator+() const {
        return *this;
    }

    /// @brief Addition operator.
    int128 operator+(const int128& rhs) const {
        return int128(value + rhs.value);
    }

    /// @brief Subtraction operator.
    int128 operator-(const int128& rhs) const {
        return int128(value - rhs.value);
    }

    /// @brief Multiplication operator.
    int128 operator*(const int128& rhs) const {
        bool neg = is_negative() != rhs.is_negative();
        uint128 a = is_negative() ? negate(value) : value;
        uint128 b = rhs.is_negative() ? negate(rhs.value) : rhs.value;
        uint128 product = a * b;
        return int128(neg ? negate(product) : product);
    }

    /// @brief Division operator.
    int128 operator/(const int128& rhs) const {
        if (rhs.is_zero()) throw std::overflow_error("division by zero");
        bool neg = is_negative() != rhs.is_negative();
        uint128 a = is_negative() ? negate(value) : value;
        uint128 b = rhs.is_negative() ? negate(rhs.value) : rhs.value;
        uint128 quotient = a / b;
        return int128(neg ? negate(quotient) : quotient);
    }

    /// @brief Modulo operator.
    int128 operator%(const int128& rhs) const {
        if (rhs.is_zero()) throw std::overflow_error("modulo by zero");
        uint128 a = is_negative() ? negate(value) : value;
        uint128 b = rhs.is_negative() ? negate(rhs.value) : rhs.value;
        uint128 rem = a % b;
        return int128(is_negative() ? negate(rem) : rem);
    }

    /// @brief Left shift operator.
    /// @param shift Number of bits to shift.
    /// @return Shifted int128 value.
    int128 operator<<(int shift) const {
        return int128(value << shift);
    }


    /// @brief Right shift operator (arithmetic).
    /// @param shift Number of bits to shift.
    /// @return Shifted int128 value.
    int128 operator>>(int shift) const {
        if (shift >= 128)
            return is_negative() ? int128(uint128(0xFFFFFFFFFFFFFFFFULL, 0xFFFFFFFFFFFFFFFFULL)) : int128(0);
        if (shift <= 0)
            return *this;
        if (!is_negative())
            return int128(value >> shift);
        // Arithmetic shift of a negative value: shift the complement (non-negative) and complement back,
        // so all vacated bits are 1
        return int128(~((~value) >> shift));
    }

    /// @brief Bitwise AND operator.
    /// @param rhs Right-hand side operand.
    /// @return Result of bitwise AND.
    int128 operator&(const int128& rhs) const { return int128(value & rhs.value); }

    /// @brief Bitwise OR operator.
    /// @param rhs Right-hand side operand.
    /// @return Result of bitwise OR.
    int128 operator|(const int128& rhs) const { return int128(value | rhs.value); }

    /// @brief Bitwise XOR operator.
    /// @param rhs Right-hand side operand.
    /// @return Result of bitwise XOR.
    int128 operator^(const int128& rhs) const { return int128(value ^ rhs.value); }

    /// @brief Bitwise NOT operator.
    /// @return Bitwise complement.
    int128 operator~() const { return int128(~value); }

     /// @brief Prefix increment (++x).
    /// @return Reference to incremented object.
    int128& operator++() { *this += int128(1); return *this; }

    /// @brief Postfix increment (x++).
    /// @return Copy of original object before increment.
    int128 operator++(int) { int128 temp = *this; ++(*this); return temp; }

    /// @brief Prefix decrement (--x).
    /// @return Reference to decremented object.
    int128& operator--() { *this -= int128(1); return *this; }

    /// @brief Postfix decrement (x--).
    /// @return Copy of original object before decrement.
    int128 operator--(int) { int128 temp = *this; --(*this); return temp; }

    /// @brief Compound assignment for addition.
    int128& operator+=(const int128& rhs) { value += rhs.value; return *this; }

    /// @brief Compound assignment for subtraction.
    int128& operator-=(const int128& rhs) { value -= rhs.value; return *this; }

    /// @brief Compound assignment for multiplication.
    int128& operator*=(const int128& rhs) { *this = *this * rhs; return *this; }

    /// @brief Compound assignment for division.
    int128& operator/=(const int128& rhs) { *this = *this / rhs; return *this; }

    /// @brief Compound assignment for modulo.
    int128& operator%=(const int128& rhs) { *this = *this % rhs; return *this; }

    /// @brief Compound left shift assignment.
    /// @param shift Number of bits to shift.
    /// @return Reference to this.
    int128& operator<<=(int shift) { value <<= shift; return *this; }

    /// @brief Compound right shift assignment (arithmetic).
    /// @param shift Number of bits to shift.
    /// @return Reference to this.
    int128& operator>>=(int shift) { *this = *this >> shift; return *this; }

    /// @brief Compound AND assignment.
    /// @param rhs Right-hand operand.
    /// @return Reference to self.
    int128& operator&=(const int128& rhs) { value &= rhs.value; return *this; }

    /// @brief Compound OR assignment.
    /// @param rhs Right-hand operand.
    /// @return Reference to self.
    int128& operator|=(const int128& rhs) { value |= rhs.value; return *this; }

    /// @brief Compound XOR assignment.
    /// @param rhs Right-hand operand.
    /// @return Reference to self.
    int128& operator^=(const int128& rhs) { value ^= rhs.value; return *this; }

    /// @brief Equality operator.
    bool operator==(const int128& rhs) const { return value == rhs.value; }

    /// @brief Inequality operator.
    bool operator!=(const int128& rhs) const { return value != rhs.value; }

    /// @brief Less-than operator.
    bool operator<(const int128& rhs) const {
        bool a_neg = is_negative();
        bool b_neg = rhs.is_negative();
        if (a_neg != b_neg)
            return a_neg;
        return value < rhs.value;   // same sign: two's complement order is the unsigned order
    }

    /// @brief Greater-than operator.
    bool operator>(const int128& rhs) const { return rhs < *this; }

    /// @brief Less-than or equal operator.
    bool operator<=(const int128& rhs) const { return !(rhs < *this); }

    /// @brief Greater-than or equal operator.
    bool operator>=(const int128& rhs) const { return !(*this < rhs); }

    /// @brief Check if number is negative.
    bool is_negative() const {
        return (value.high() & (1ULL << 63)) != 0;
    }

    /// @brief Check if value is zero.
    bool is_zero() const {
        return value.is_zero();
    }

    /// @brief Check if number is even.
    bool is_even() const {
        return value.is_even();
    }

    /// @brief Check if number is odd.
    bool is_odd() const {
        return value.is_odd();
    }

    /// @brief Convert to decimal string.
    std::string toString() const {
        if (is_negative()) return "-" + negate(value).toString();
        return value.toString();
    }

    /// @brief Output stream operator.
    friend std::ostream& operator<<(std::ostream& os, const int128& val) {
        os << val.toString();
        return os;
    }

    /// @brief Input stream operator.
    friend std::istream& operator>>(std::istream& is, int128& val) {
        std::string s;
        is >> s;
        bool neg = false;
        size_t i = 0;
        if (!s.empty() && s[0] == '-') { neg = true; ++i; }
        uint128 mag = uint128(0);
        for (; i < s.size(); ++i) {
            if (s[i] < '0' || s[i] > '9') throw std::invalid_argument("Invalid int128 input");
            mag = mag * uint128(10) + uint128(s[i] - '0');
        }
        val = int128(neg ? negate(mag) : mag);
        return is;
    }

    /// @brief Get absolute value.
    int128 abs() const {
        return is_negative() ? int128(negate(value)) : *this;
    }

    /// @brief Extract internal representation (for debugging or advanced use).
    uint128 raw() const { return value; }
    
    /// @brief Retrieves the high 64 bits of the 128-bit unsigned integer.
    /// @return The high 64 bits.
    uint64_t high() const { return value.high(); }
    /// @brief Retrieves the low 64 bits of the 128-bit unsigned integer.
    /// @return The low 64 bits.
    uint64_t low() const { return value.low(); }
};

/// @brief Free function abs overload for int128.
inline int128 abs(const int128& x) {
    return x.abs();
}


/// @brief Compute the greatest common divisor using Binary GCD (Stein's algorithm) for signed int128
/// @param a First number
/// @param b Second number
/// @return gcd(abs(a), abs(b)) as an int128
inline int128 gcd(const int128& a, const int128& b) {
    if (a.is_zero()) return b.abs();
    if (b.is_zero()) return a.abs();

    uint128 ua = uint128(a.abs());
    uint128 ub = uint128(b.abs());

    // Count trailing zeros of both a and b
    int shift = std::min(ua.ctz(), ub.ctz());

    // Make both numbers odd
    ua >>= ua.ctz();
    ub >>= ub.ctz();

    // Both are odd. The difference of two odd numbers is even: remove its trailing zeros.
    while (ua != ub) {
        if (ua > ub) {
            ua -= ub;
            ua >>= ua.ctz();
        }
        else {
            ub -= ua;
            ub >>= ub.ctz();
        }
    }

    ua <<= shift; 
	ua &= uint128(0x7FFFFFFFFFFFFFFF,0xFFFFFFFFFFFFFFFF); // Ensure we mask out the sign bit
    return int128(ua);
}

/// @brief Compute the least common multiple for signed int128 values
/// @param a First number
/// @param b Second number
/// @return lcm(abs(a), abs(b)) as an int128
inline int128 lcm(const int128& a, const int128& b) {
    if (a.is_zero() || b.is_zero())
        return int128(0);

    int128 gcd_ab = gcd(a, b);
    uint128 ua = uint128(a.abs());
    uint128 ub = uint128(b.abs());

    uint128 reduced = ua / uint128(gcd_ab.abs());
    reduced *= ub;
    reduced &= uint128(0x7FFFFFFFFFFFFFFF, 0xFFFFFFFFFFFFFFFF); // Ensure we mask out the sign bit
    return int128(reduced);
}

#include <limits>

//-----------------------------------------------------------------------------
// std::numeric_limits<int128> specialization
//-----------------------------------------------------------------------------


namespace std {
    template<>
    class numeric_limits<int128> {
    public:
        static constexpr bool is_specialized = true;
        static constexpr bool is_signed = true;
        static constexpr bool is_integer = true;
        static constexpr bool is_exact = true;
        static constexpr bool has_infinity = false;
        static constexpr bool has_quiet_NaN = false;
        static constexpr bool has_signaling_NaN = false;
        static constexpr float_denorm_style has_denorm = denorm_absent;
        static constexpr bool has_denorm_loss = false;
        static constexpr float_round_style round_style = round_toward_zero;
        static constexpr bool is_iec559 = false;
        static constexpr bool is_bounded = true;
        static constexpr bool is_modulo = false; // signed integer is not modulo in the same sense
        static constexpr int digits = 127; // one bit for sign
        static constexpr int digits10 = 38; // floor(log10(2^127 - 1))
        static constexpr int max_digits10 = 0;
        static constexpr int radix = 2;
        static constexpr int min_exponent = 0;
        static constexpr int min_exponent10 = 0;
        static constexpr int max_exponent = 0;
        static constexpr int max_exponent10 = 0;
        static constexpr bool traps = false;
        static constexpr bool tinyness_before = false;

        static constexpr int128 min() noexcept {
            return int128(uint128(0x8000000000000000ULL, 0x0000000000000000ULL)); // -2^127
        }
        static constexpr int128 lowest() noexcept { return min(); }
        static constexpr int128 max() noexcept {
            return int128(uint128(0x7FFFFFFFFFFFFFFFULL, 0xFFFFFFFFFFFFFFFFULL)); // 2^127 - 1
        }
        static constexpr int128 epsilon() noexcept { return int128(0); }
        static constexpr int128 round_error() noexcept { return int128(0); }
        static constexpr int128 infinity() noexcept { return int128(0); }
        static constexpr int128 quiet_NaN() noexcept { return int128(0); }
        static constexpr int128 signaling_NaN() noexcept { return int128(0); }
        static constexpr int128 denorm_min() noexcept { return int128(0); }
    };
}


#endif // INT128_PRECISION

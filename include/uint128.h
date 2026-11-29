#ifndef UINT128_PRECISION
#define UINT128_PRECISION

/**
* @file uint128.h
* @brief header file for a 128bits integer class
*/
/*
 *******************************************************************************
 *
 *
 *                       Copyright (c) 2025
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
 * Module name     :   uint128.h
 * Module ID Nbr   :
 * Description     :   A 128bit unsigned integer class
 * --------------------------------------------------------------------------
 * Change Record   :
 *
 * Version	Author/Date		Description of changes
 * -------  ---------------	----------------------
 * 01.01	HVE/15-May-2025	Initial release
 * 01.02    HVE/8-Jul-2025  added a simpel optimization for 128bits %,*,% operator
 *                          and added constrcutor for uint128(std::string)
 * 01.03    HVE/10-Jul-2025 Added narrow_cast() template function to allow casting to smaller integral types
 * 01.04    HVE/21-Jul-2025 Fixed a bug in the divsion of 128bits with 64bits.
 * 01.05    HVE/26-Jul-2025 Added the missing ! operator, plus added some more constructions and conversions
 * 01.06    HVE/09-Aug-2025 add numeric_limits<uint128> support and henerally clean up of the code
 * 01.07    HVE/19-Nov-2026 Fixed uint128 * uint64_t, which did not wrap modulo 2^128 when the product overflowed
 *                          (the upper word of _high * rhs was added to the result). This also affected
 *                          uint128 * uint128 when one operand is below 2^64.
 *                          Fixed multiply_128x128(): the carry of the middle sum was added at bit 128 instead of bit 192.
 *                          Fixed bit_length() and log2() for values below 2^64.
 *                          gcd() and lcm() take their arguments by value (they changed the caller's values, so lcm()
 *                          was wrong), and the binary gcd removes trailing zeros from the reduced operand (it could
 *                          loop about a/b times).
 *                          Conversion to double and float is correctly rounded (it rounded the two words separately).
 * 
 * End of Change Record
 * --------------------------------------------------------------------------
*/


/* define version string */
[[maybe_unused]] static char _VUINT128_[] = "@(#)uint128.h 01.07 -- Copyright (C) Henrik Vestermark";

#include <iostream>
#include <iomanip>
#include <stdexcept>
#include <cstdint>
#include <string>
#include <sstream>
#include <limits>
#include <cmath>

/// @brief Math utilities namespace
/// @date 2025-05-03


/// @brief Unsigned 128-bit integer class.
/// @details Supports basic arithmetic, bitwise, comparison, and stream operations.
class uint128 {
private:
    uint64_t _high; ///< High 64 bits.
    uint64_t _low;  ///< Low 64 bits.

    /// @brief Count leading zeros of a 64-bit word. 
    /// @param x The value to count leading zeros
    static inline int clz64(uint64_t x) {
        if (x == 0) return 64;
        int n = 0;
        while ((x & (1ULL << 63)) == 0) {
            x <<= 1;
            ++n;
        }
        return n;
    }

    /// @brief count trailing zeros in a 64-bit word
	/// @param x The value to count trailing zeros
    static inline int ctz64(uint64_t x) {
        if (x == 0) return 64;
        int n = 0;
        while ((x & 1) == 0) {
            x >>= 1;
            ++n;
        }
        return n;
    }

    /// @brief Multiply two 64-bit unsigned integers and split the 128-bit product
    ///        into high and low 64-bit words.
    /// @param a  First operand (unsigned 64-bit).
    /// @param b  Second operand (unsigned 64-bit).
    /// @param hi Output reference receiving the upper 64 bits of the product.
    /// @param lo Output reference receiving the lower 64 bits of the product.
    /// @details Portable, branch-free school-book algorithm that performs four
    ///          32 � 32 ? 64 multiplications and the required carry handling.
    static inline void mul64(uint64_t a, uint64_t b, uint64_t& hi, uint64_t& lo) {
        uint64_t a_lo = (uint32_t)a;
        uint64_t a_hi = a >> 32;
        uint64_t b_lo = (uint32_t)b;
        uint64_t b_hi = b >> 32;

        uint64_t p0 = a_lo * b_lo;
        uint64_t p1 = a_lo * b_hi;
        uint64_t p2 = a_hi * b_lo;
        uint64_t p3 = a_hi * b_hi;

        uint64_t mid = (p0 >> 32) + (p1 & 0xFFFFFFFF) + (p2 & 0xFFFFFFFF);
        hi = p3 + (p1 >> 32) + (p2 >> 32) + (mid >> 32);
        lo = (mid << 32) | (p0 & 0xFFFFFFFF);
    }

    /// @brief Multiply two 64-bit unsigned integers and return the full 128-bit
    ///        product packed in a \c uint128 value.
    /// @param a First operand (unsigned 64-bit).
    /// @param b Second operand (unsigned 64-bit).
    /// @return 128-bit product as \c uint128 {high, low}.
    /// @details Falls back to a four-mul school-book path; a fast early-exit is
    ///          taken when both operands are smaller than 2^32.
    static inline uint128 mul64to128(uint64_t a, uint64_t b) {
        uint64_t a_hi = a >> 32;
        uint64_t b_hi = b >> 32;
        if (a_hi == 0 && b_hi == 0)
            return uint128(a * b);       // No overflow since both a and b is < 2^32
        uint64_t a_lo = (uint32_t)a;
        uint64_t b_lo = (uint32_t)b;
        uint64_t p0 = a_lo * b_lo;
        uint64_t p1 = a_lo * b_hi;
        uint64_t p2 = a_hi * b_lo;
        uint64_t p3 = a_hi * b_hi;
        uint64_t mid = (p0 >> 32) + (p1 & 0xFFFFFFFF) + (p2 & 0xFFFFFFFF);
        return uint128(p3 + (p1 >> 32) + (p2 >> 32) + (mid >> 32), (mid << 32) | (p0 & 0xFFFFFFFF));
    }

    /// @brief The top 64 bits of a value with _high != 0, with bit 0 set if any bit below them is set (sticky bit).
    /// @param sh Receives the number of bits below the top 64 bits (1..64).
    /// @details Rounding the result to 53 or 24 bits rounds exactly as the full value would.
    uint64_t top64_sticky(int& sh) const {
        sh = 64 - clz64(_high);
        if (sh == 64)                                   // a shift by 64 is undefined
            return _high | (_low != 0 ? 1 : 0);
        return (_high << (64 - sh)) | (_low >> sh) | ((_low << (64 - sh)) != 0 ? 1 : 0);
    }

public:
    /// @brief Default constructor. Initializes to 0.
    explicit constexpr uint128() : _high(0), _low(0) {}

    /// @brief Constructor from uint64_t value.
    /// @param low The lower 64 bits.
    explicit constexpr uint128(uint64_t low) : _high(0), _low(low) {}

    /// @brief Constructor from two uint64_t values.
    /// @param high The higher 64 bits.
    /// @param low The lower 64 bits.
    explicit constexpr uint128(uint64_t high, uint64_t low) : _high(high), _low(low) {}

    /// @brief Copy constructor.
    /// @param rhs Another uint128 object.
    constexpr uint128(const uint128& rhs) : _high(rhs._high), _low(rhs._low) {}

    /// @brief Constructor from string using decimal format.
    /// @param str The decimal string to parse.
    explicit uint128(const std::string& str) {
        *this = uint128(0);
        for (char c : str) {
            if (c < '0' || c > '9')
                throw std::invalid_argument("Invalid digit in uint128 string");
            *this = *this * uint128(10) + uint128(c - '0');
        }
    }

    /// @brief Narrow the lower 64 bits of the 128-bit value to a smaller integral type.
    /// @tparam T The target integral type to convert to (e.g., uint32_t, unsigned long).
    /// @return The lower portion of the 128-bit value as type T.
    /// @note This conversion discards the upper 64 bits and does not perform range checks.
    /// @warning If the value in the upper 64 bits is nonzero, this will silently truncate.
    /// @throws static_assert if T is not an integral type.
    template <typename T>
    T narrow_cast() const {
        static_assert(std::is_integral<T>::value, "Can only narrow to integral types");
        return static_cast<T>(_low);
    }

    /// @brief Explicit conversion to char.
    /// @return Lower 8 bits as char.
    explicit operator char() const { return narrow_cast<char>(); }

    /// @brief Explicit conversion to short.
    /// @return Lower 16 bits as short.
    explicit operator short() const { return narrow_cast<short>(); }

    /// @brief Explicit conversion to int.
    /// @return The lower 32 bits of the 128-bit value as an int.
    explicit operator int() const { return narrow_cast<int>(); }

    /// @brief Explicit conversion to long.
    /// @return The lower bits of the 128-bit value as an long.
    /// @note On most platforms, this is 32-bit (Windows) or 64-bit (Linux/macOS).
    explicit operator long() const { return narrow_cast<long>(); }

    /// @brief Explicit conversion to long long.
    /// @return The lower 64 bits of the 128-bit value as an long long.
    explicit operator long long() const { return narrow_cast<long long>(); }

    /// @brief Explicit conversion to unsigned short.
    /// @return Lower 16 bits as unsigned short.
    explicit operator unsigned short() const { return narrow_cast<unsigned short>(); }

    /// @brief Explicit conversion to unsigned char.
    /// @return Lower 8 bits as unsigned char.
    explicit operator unsigned char() const { return narrow_cast<unsigned char>();  }

    /// @brief Explicit conversion to unsigned int.
    /// @return The lower 32 bits of the 128-bit value as an unsigned int.
    explicit operator unsigned int() const { return narrow_cast<unsigned int>(); }

    /// @brief Explicit conversion to unsigned long.
    /// @return The lower bits of the 128-bit value as an unsigned long.
    /// @note On most platforms, this is 32-bit (Windows) or 64-bit (Linux/macOS).
    explicit operator unsigned long() const { return narrow_cast<unsigned long>(); }

    /// @brief Explicit conversion to unsigned long long.
    /// @return The lower 64 bits of the 128-bit value as an unsigned long long.
    explicit operator unsigned long long() const { return narrow_cast<unsigned long long>(); }

    /// @brief Convert to float (explicit).
    /// @return The value rounded to nearest float (ties to even).
    explicit operator float() const { return to_float(); }

    /// @brief Convert to double (explicit).
    /// @return The value rounded to nearest double (ties to even).
    explicit operator double() const { return to_double(); }

    /// @brief Convert to double.
    /// @return The value rounded to nearest double (ties to even).
    /// @details The top 64 bits are converted with a sticky bit for all bits below them, so the value
    ///          is rounded once. Converting the two words separately rounds twice.
    double to_double() const {
        if (_high == 0) return static_cast<double>(_low);
        int sh;
        const uint64_t top = top64_sticky(sh);
        return std::ldexp(static_cast<double>(top), sh);
    }

    /// @brief Convert to float.
    /// @return The value rounded to nearest float (ties to even), as to_double().
    float to_float() const {
        if (_high == 0) return static_cast<float>(_low);
        int sh;
        const uint64_t top = top64_sticky(sh);
        return std::ldexp(static_cast<float>(top), sh);
    }

	/// @brief Assignment operator.
    /// @brief Addition operator.
    uint128 operator+(const uint128& rhs) const {
        uint128 result;
        result._low = _low + rhs._low;
        result._high = _high + rhs._high + (result._low < _low);
        return result;
    }

    /// @brief Subtraction operator.
    uint128 operator-(const uint128& rhs) const {
        uint128 result;
        result._low = _low - rhs._low;
        result._high = _high - rhs._high - (_low < rhs._low);
        return result;
    }

    /// @brief Unary plus.
    uint128 operator+() const { return *this; }

    /// @brief Unary minus (two's complement).
    uint128 operator-() const { return uint128(0, 0) - *this; }

    /// @brief Multiplication operator uint128*uint64_t.
    /// @param rhs The right multiplier.
    /// @return the result as an uint128 value
    /// Any overflow in result._high is ignored as per convention when multiplying uint64_t * uint64_t
    uint128 operator*(const uint64_t& rhs) const {
        if (*this == uint128(0) || rhs == 0) return uint128(0);
        if (*this == uint128(1)) return uint128(rhs);
		if (rhs == 1) return *this; // fast path for divisor of 1
        if (_high == 0) { // low * rhs can overflow. and we need to ctach it
            return mul64to128(_low, rhs); // compute full 128-bit product
        }
		if (_low == 0) //any overflow in high is discarded
            return uint128(_high * rhs, 0); // fast path for large numbers. 

        // exact power-of-two shortcut
        if ((rhs & (rhs - 1)) == 0)
            return *this << ctz64(rhs);
        
        // General case: (_high * rhs << 64) + (_low * rhs), modulo 2^128.
        // Only the low word of _high * rhs reaches the result; its upper word is above bit 128.
        uint64_t low_low, low_high;
        mul64(_low, rhs, low_high, low_low);
        return uint128(_high * rhs + low_high, low_low);
    }

    /// @brief Multiplication operator. uint128 * uint128
    /// @param rhs The right multiplier.
    /// @return the result as an uint128 value
     /// Any overflow in result._high is ignored as per convention when multiplying uint64_t * uint64_t
    uint128 operator*(const uint128& rhs) const {
        if (*this == uint128(0) || rhs == uint128(0)) return uint128(0);
        if (*this == uint128(1)) return rhs;
        if (rhs == uint128(1)) return *this;
        if (rhs._high == 0)
			return uint128(*this * rhs._low);  // do u128*uint64_t operation
        if (_high == 0 && rhs._high != 0)  // swap and do uint128 * uint64_t operation
            return rhs * (*this);
        // test for base case like a * 0 and a * 1 is handle in the above uint128*uint64_t which will
        // be trigged since one of the operand is a uint64_t value

        uint64_t a32 = _low >> 32;
        uint64_t a00 = _low & 0xFFFFFFFF;
        uint64_t b32 = rhs._low >> 32;
        uint64_t b00 = rhs._low & 0xFFFFFFFF;

        uint128 result;
        uint64_t lowlow = a00 * b00;
        uint64_t lowhigh = a00 * b32;
        uint64_t highlow = a32 * b00;
        uint64_t highhigh = a32 * b32;

        uint64_t carry = (lowlow >> 32) + (lowhigh & 0xFFFFFFFF) + (highlow & 0xFFFFFFFF);
        result._low = (lowlow & 0xFFFFFFFF) | (carry << 32);
        result._high = _high * rhs._low + _low * rhs._high + highhigh + (lowhigh >> 32) + (highlow >> 32) + (carry >> 32);

        return result;
    }

    /// @brief Division by uint64_t (portable version).
    /// @param rhs The divisor.
    /// @return Quotient.
    /// check for base case like division by 1 or both operand can fir an uint64_t value
    /// @throws std::overflow_error if divisor is zero.
    uint128 operator/(uint64_t rhs) const {
        if (rhs == 0)
            throw std::overflow_error("uint128::operator / - divide by zero");
        if (rhs == 1)
            return *this; // fast path for divisor of 1
        if (_high == 0)
            return uint128(0, _low / rhs); // fast path for small numbers

        // exact power-of-two shortcut
        if ((rhs & (rhs - 1)) == 0)
            return *this >> ctz64(rhs);

        // 1) divide the high half
        uint64_t q_high = _high / rhs;
        uint64_t rem = _high % rhs;

        uint128 quotient(q_high, 0);

        if (rem == 0) {
            quotient._low = _low / rhs;
            return quotient;
        }

        uint128 combined = uint128(rem, _low);

        const int b = 64 - clz64(rhs);
        int shift = 128 - clz64(rem) - b;

        while (shift > 0) {
            uint128 sub = uint128(rhs) << shift;
            if (combined >= sub) {
                combined -= sub;
                quotient._low |= uint64_t(1) << shift;
            }
            else {
                combined -= sub >> 1;
                quotient._low |= uint64_t(1) << (shift - 1);
            }

            if (combined._high == 0) {
                quotient._low |= combined._low / rhs;
                return quotient;
            }

            shift = 128 - clz64(combined._high) - b;
        }

        if (combined >= uint128(rhs)) {
            combined -= uint128(rhs);
            quotient._low += 1;
        }

        return quotient;
    }

    /// @brief Division by uint128 (portable version).
    /// @param rhs The divisor.
    /// @return Quotient.
    /// Call the uint128/uint_64_t if rhs operand fits an uint64_t value 
    /// Use a fast early out by optimize the shifting for reduce number of loops 
    /// @throws std::overflow_error if divisor is zero.
    uint128 operator/(const uint128& rhs) const {
		if (rhs._high == 0 && rhs._low == 0)
			throw std::overflow_error("uint128::operator / - divide by zero");
        if (*this == uint128(0)) return uint128(0);
        if (rhs == uint128(1)) return *this;
        if (rhs._high == 0)
            return uint128(*this / rhs._low);
        if (*this < rhs)
            return uint128(0);
        if (*this == rhs)
            return uint128(1);

        uint128 dividend = *this;
        uint128 divisor = rhs;
        uint128 quotient = uint128(0);

        // Calculate bit lengths
        auto bitlen = [](const uint128& x) -> int {
            return x._high ? (64 + (64 - clz64(x._high))) : (64 - clz64(x._low));
            };
        int shift = bitlen(dividend) - bitlen(divisor);

        // Pre-shift divisor
        divisor <<= shift;
        while (shift >= 0) {
            if (dividend < divisor) {
                divisor >>= 1;
                --shift;
                continue;
            }

            dividend -= divisor;
            quotient |= uint128(0, 1ULL << shift);
            divisor >>= 1;
            --shift;
        }

        return quotient;
    }

    /// @brief Modulo by uint64_t (portable version).
    /// @param rhs The divisor.
    /// @return Remainder.
    /// handle base case like modulo exact power of two, 
    /// @throws std::overflow_error if divisor is zero.
    uint64_t operator%(uint64_t rhs) const {
        // Fast modulus: returns remainder only
        if (rhs == 0)
            throw std::overflow_error("uint128::operator % - divide by zero");
        // Base case
        if (_high == 0)
            return _low % rhs;

        // exact power-of-two shortcut
        if ((rhs & (rhs - 1)) == 0)
            return _low & (rhs-1);

        const uint64_t rem = _high % rhs;
        if (rem == 0)
            return _low % rhs;

        uint128 combined = uint128(rem, _low);
        const int b = 64 - clz64(rhs);
        int shift = 128 - clz64(rem) - b;
        while (shift > 0) {
            uint128 sub = uint128(rhs) << shift;
            if (combined >= sub)
                combined -= sub; 
            else {
                combined -= sub >> 1;
            }
            if (combined._high == 0)  // If we drop below 64bit then do the mod directly using 64bit arithmetic.
                return combined._low % rhs;  // early out 
            shift = 128 - clz64(combined._high)-b;
        }

        if (combined >= uint128(rhs)) // still needed in eadge cases
           combined -= uint128(rhs);

        return combined._low;
    }

    /// @brief Modulo operator. Performing uint128 % uint128
	/// @param rhs The divisor
    /// a specialized version for uint128%uint128 (like the division) would reuire us to use 192bits arithmetic.
    uint128 operator%(const uint128& rhs) const {
        if (rhs._high == 0)
            return uint128(*this % rhs._low); // do 128%64 bit operation
        if (*this < rhs)
            return *this;       // x % y == x when x < y
        if (*this == rhs)
            return uint128(0);  // x % x == 0
        return *this - (*this / rhs) * rhs;
    }

    /// @brief Left shift operator.
	/// @param shift Number of bits to shift left.
    uint128 operator<<(int shift) const {
        if (shift == 0) return *this;
        if (shift >= 128) return uint128(0, 0);
        if (shift >= 64) return uint128(_low << (shift - 64), 0);
        return uint128((_high << shift) | (_low >> (64 - shift)), _low << shift);
    }

    /// @brief Right shift operator.
	/// @param shift Number of bits to shift right.
    uint128 operator>>(int shift) const {
        if (shift == 0) return *this;
        if (shift >= 128) return uint128(0, 0);
        if (shift >= 64) return uint128(0, _high >> (shift - 64));
        return uint128(_high >> shift, (_high << (64 - shift)) | (_low >> shift));
    }

    /// @brief Bitwise AND operator.
	/// @param rhs The value to AND with.
    uint128 operator&(const uint128& rhs) const { return uint128(_high & rhs._high, _low & rhs._low); }

    /// @brief Bitwise OR operator.
	/// @param rhs The value to OR with.
    uint128 operator|(const uint128& rhs) const { return uint128(_high | rhs._high, _low | rhs._low); }

    /// @brief Bitwise XOR operator.
	/// @param rhs The value to XOR with.
    uint128 operator^(const uint128& rhs) const { return uint128(_high ^ rhs._high, _low ^ rhs._low); }

    /// @brief Bitwise NOT operator.
	/// @return Bitwise negation of the 128-bit integer.
    uint128 operator~() const { return uint128(~_high, ~_low); }

    /// @brief Logical NOT operator (true if value is zero).
    bool operator!() const { return _high == 0 && _low == 0; }

    /// @brief Pre-increment operator.
	/// @return Reference to this object after increment.
    uint128& operator++() { *this = *this + uint128(1); return *this; }

    /// @brief Post-increment operator.
    /// 
    uint128 operator++(int) { uint128 temp = *this; *this = *this + uint128(1); return temp; }

    /// @brief Pre-decrement operator.
	/// @return Reference to this object after decrement.
    uint128& operator--() { *this = *this - uint128(1); return *this; }

    /// @brief Post-decrement operator.
	/// @return Reference to this object before decrement.
    uint128 operator--(int) { uint128 temp = *this; *this = *this - uint128(1); return temp; }

    /// @brief Addition assignment operator.
    /// @param rhs The value to add.
    /// @return Reference to this object after addition.
    uint128& operator+=(const uint128& rhs) { *this = *this + rhs; return *this; }

    /// @brief Subtraction assignment operator.
    /// @param rhs The value to subtract.
    /// @return Reference to this object after subtraction.
    uint128& operator-=(const uint128& rhs) { *this = *this - rhs; return *this; }

    /// @brief Multiplication assignment operator.
    /// @param rhs The value to multiply.
    /// @return Reference to this object after multiplication.
    uint128& operator*=(const uint128& rhs) { *this = *this * rhs; return *this; }

    /// @brief Division assignment operator.
    /// @param rhs The value to divide by.
    /// @return Reference to this object after division.
    /// @throws std::overflow_error if divisor is zero.
    uint128& operator/=(const uint128& rhs) { *this = *this / rhs; return *this; }

    /// @brief Modulo assignment operator.
    /// @param rhs The value to divide by.
    /// @return Reference to this object after division.
    /// @throws std::overflow_error if divisor is zero.
    uint128& operator%=(const uint128& rhs) { *this = *this % rhs; return *this; }

    /// @brief Left shift assignment operator.
    /// @param shift Number of bits to shift left.
    /// @return Reference to this object after shift.
    uint128& operator<<=(int shift) { *this = *this << shift; return *this; }

    /// @brief Right shift assignment operator.
    /// @param shift Number of bits to shift right.
    /// @return Reference to this object after shift.
    uint128& operator>>=(int shift) { *this = *this >> shift; return *this; }

    /// @brief Bitwise AND assignment operator.
    /// @param rhs The value to AND with.
    /// @return Reference to this object after AND.
    uint128& operator&=(const uint128& rhs) { *this = *this & rhs; return *this; }

    /// @brief Bitwise OR assignment operator.
    /// @param rhs The value to OR with.
    /// @return Reference to this object after OR.
    uint128& operator|=(const uint128& rhs) { *this = *this | rhs; return *this; }

    /// @brief Bitwise XOR assignment operator.
    /// @param rhs The value to XOR with.
    /// @return Reference to this object after XOR.
    uint128& operator^=(const uint128& rhs) { *this = *this ^ rhs; return *this; }

    /// @brief Equality operator.
	/// @param rhs The value to compare with.
    bool operator==(const uint128& rhs) const { return _high == rhs._high && _low == rhs._low; }

    /// @brief Inequality operator.
	/// @param rhs The value to compare with.
    bool operator!=(const uint128& rhs) const { return !(*this == rhs); }

    /// @brief Less-than operator.
	/// @param rhs The value to compare with.
    bool operator<(const uint128& rhs) const { return _high < rhs._high || (_high == rhs._high && _low < rhs._low); }

    /// @brief Greater-than or equal operator.
	/// @param rhs The value to compare with.
    bool operator>=(const uint128& rhs) const { return !(*this < rhs); }

    /// @brief Greater-than operator.
	/// @param rhs The value to compare with.
    bool operator>(const uint128& rhs) const { return rhs < *this; }

    /// @brief Less-than or equal operator.
    /// @param rhs The value to compare with.
    bool operator<=(const uint128& rhs) const { return !(*this > rhs); }

    /// @brief Retrieves the high 64 bits of the 128-bit unsigned integer.
    /// @return The high 64 bits.
    uint64_t high() const { return _high; }

    /// @brief Retrieves the low 64 bits of the 128-bit unsigned integer.
    /// @return The low 64 bits.
    uint64_t low() const { return _low; }

    /// @brief Sets the high 64 bits of the 128-bit unsigned integer.
    /// @param set The value to set as the high 64 bits.
    /// @return The updated high 64 bits.
    uint64_t high(const uint64_t set) { _high = set; return _high; }

    /// @brief Sets the low 64 bits of the 128-bit unsigned integer.
    /// @param set The value to set as the low 64 bits.
    /// @return The updated low 64 bits.
    uint64_t low(const uint64_t set) { _low = set; return _low; }

    /// @brief Returns true if the number is zero.
    bool is_zero() const { return _high == 0 && _low == 0; }

    /// @brief Returns true if the number is even.
    bool is_even() const { return (_low & 1) == 0; }

    /// @brief Returns true if the number is odd.
    bool is_odd() const { return (_low & 1) == 1; }

    /// @brief Convert to decimal string.
	/// @return String representation of the 128-bit integer.
    std::string toString() const {
        if (_high == 0) return std::to_string(_low);
        std::string result;
        uint128 tmp = *this;
        while (tmp != uint128(0)) {
            uint128 q = tmp / uint128(10);
            uint128 r = tmp - q * uint128(10);
            result = char('0' + r._low) + result;
            tmp = q;
        }
        return result;
    }

    /// @brief Count leading zeros in a uint128 type.
    /// @return Number of leading zero bits in the 128-bit integer.
    int clz() const {
        if (_high != 0) {
            uint64_t v = _high;
            int count = 0;
            while ((v & (1ULL << 63)) == 0) {
                v <<= 1;
                count++;
            }
            return count;
        }
        else {
            if (_low != 0) {
                uint64_t v = _low;
                int count = 0;
                while ((v & (1ULL << 63)) == 0) {
                    v <<= 1;
                    count++;
                }
                return 64 + count;
            }
            else 
                return 128; // Zero value
        }
    }

    /// @brief Count trailing zeros in a uint128 type
    /// @return Number of trailing zero bits in the 128-bit integer.
    int ctz() const {
        if (_low != 0) {
            uint64_t v = _low;
            int count = 0;
            while ((v & 1) == 0) {
                v >>= 1;
                count++;
            }
            return count;

        }
        else {
            if (_high != 0) {
                uint64_t v = _high;
                int count = 0;
                while ((v & 1) == 0) {
                    v >>= 1;
                    count++;
                }
                return 64 + count;
            }
            else 
                return 128; // Zero value
        }
    }

    /// @brief Count number of set bits (population count).
    /// @return Number of set bits in the 128-bit integer.
    int popcount() const {
        uint64_t v1 = _high, v2 = _low;
        int count = 0;
        while (v1) { count += v1 & 1; v1 >>= 1; }
        while (v2) { count += v2 & 1; v2 >>= 1; }
        return count;
    }

    /// @brief Get bit length of the number.
    /// @return Position of the highest set bit + 1 (0 if zero).
    int bit_length() const {
        return 128 - clz();     // clz() counts all 128 bits and is 128 for zero
    }

    /// @brief Fused multiply-add: (*this) * a + b
    uint128 fma(const uint128& a, const uint128& b) const {
        return (*this * a) + b;
    }

    /// @brief Check if the number is power of two.
    /// @return True if power of two, false otherwise.
    bool is_power_of_two() const {
        return *this != uint128(0) && (*this & (*this - uint128(1))) == uint128(0);
    }
    
    /// @brief Compute floor(log2(n)) for uint128.
    /// @return Floor of base-2 logarithm of the number.
    int log2() const {
        return bit_length() - 1;
    }

    /// @brief Output stream operator.
    friend std::ostream& operator<<(std::ostream& os, const uint128& value) {
        os << value.toString();
        return os;
    }

    /// @brief Input stream operator.
    friend std::istream& operator>>(std::istream& is, uint128& value) {
        std::string input;
        is >> input;
        value = uint128(0);
        for (char c : input) {
            if (c < '0' || c > '9')
                throw std::invalid_argument("Invalid input for uint128");
            value = value * uint128(10) + uint128(c - '0');
        }
        return is;
    }
};

// Supporting auxiliary inline functions

/// @brief Compute the greatest common divisor using Binary GCD (Stein's algorithm)
/// @param a First positive number
/// @param b Second positive number
/// @return gcd(a, b)
inline uint128 gcd(uint128 a, uint128 b) {
    if (a == uint128(0)) return b;
    if (b == uint128(0)) return a;

    // Count trailing zeros of both a and b
    int shift = std::min(a.ctz(), b.ctz());

    // Make both numbers odd
    a >>= a.ctz();
    b >>= b.ctz();

    // Both are odd. The difference of two odd numbers is even: remove its trailing zeros.
    while (a != b) {
        if (a > b) {
            a -= b;
            a >>= a.ctz();
        }
        else {
            b -= a;
            b >>= b.ctz();
        }
    }

    return a << shift;
}

/// @brief Least Common Multiple using GCD-based reduction.
/// @param a First number
/// @param b Second number
/// @return Least common multiple of a and b
inline uint128 lcm(uint128 a, uint128 b) {
    if (a == uint128(0) || b == uint128(0))
        return uint128(0, 0);

    uint128 gcd_ab = gcd(a, b);
    uint128 reduced = a / gcd_ab;
    return reduced * b;
}

/// @brief Multiply two uint128 values to produce a 256-bit result (high and low 128-bit halves).
/// @param a The left-hand side operand.
/// @param b The right-hand side operand.
/// @param high [out] The upper 128 bits of the 256-bit product.
/// @param low  [out] The lower 128 bits of the 256-bit product.
inline void multiply_128x128(const uint128& a, const uint128& b, uint128& high, uint128& low) {
    const uint64_t a_lo = a.low();
    const uint64_t a_hi = a.high();
    const uint64_t b_lo = b.low();
    const uint64_t b_hi = b.high();

    // Step 1: 64-bit partial products
    uint128 p0 = uint128(a_lo) * b_lo; // low * low
    uint128 p1 = uint128(a_lo) * b_hi; // low * high
    uint128 p2 = uint128(a_hi) * b_lo; // high * low
    uint128 p3 = uint128(a_hi) * b_hi; // high * high

    // Step 2: middle sum
    uint128 mid = p1 + p2;
    bool carry_mid = mid < p1;

    // Step 3: add lower to low
    uint128 mid_shifted = mid << 64;
    low = p0 + mid_shifted;
    bool carry_low = low < p0;

    // Step 4: high = p3 + (mid >> 64) + carries
    high = p3 + (mid >> 64);
    if (carry_mid)
        high = high + (uint128(1) << 64);   // the middle sum is at bit 64, so its carry is bit 192
    if (carry_low)
        high = high + uint128(1);
}


//-----------------------------------------------------------------------------
// std::numeric_limits<uint128> specialization
//-----------------------------------------------------------------------------

namespace std {
    template<>
    class numeric_limits<uint128> {
    public:
        static constexpr bool is_specialized = true;
        static constexpr bool is_signed = false;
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
        static constexpr bool is_modulo = true;
        static constexpr int digits = 128;
        static constexpr int digits10 = 38; // floor(log10(2^128 - 1))
        static constexpr int max_digits10 = 0;
        static constexpr int radix = 2;
        static constexpr int min_exponent = 0;
        static constexpr int min_exponent10 = 0;
        static constexpr int max_exponent = 0;
        static constexpr int max_exponent10 = 0;
        static constexpr bool traps = false;
        static constexpr bool tinyness_before = false;

        static constexpr uint128 min() noexcept { return uint128(0); }
        static constexpr uint128 lowest() noexcept { return uint128(0); }
        static constexpr uint128 max() noexcept { return uint128(~uint64_t(0), ~uint64_t(0)); }
        static constexpr uint128 epsilon() noexcept { return uint128(0); }
        static constexpr uint128 round_error() noexcept { return uint128(0); }
        static constexpr uint128 infinity() noexcept { return uint128(0); }
        static constexpr uint128 quiet_NaN() noexcept { return uint128(0); }
        static constexpr uint128 signaling_NaN() noexcept { return uint128(0); }
        static constexpr uint128 denorm_min() noexcept { return uint128(0); }
    };
};


#endif

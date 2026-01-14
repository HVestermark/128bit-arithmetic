#ifndef FLOAT128_PRECISION
#define FLOAT128_PRECISION

/**
* @file float128.h
* @brief 128-bit floating-point class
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
 * Module name     :   float128.h
 * Module ID Nbr   :
 * Description     :   A 128bit floating-point class
 * --------------------------------------------------------------------------
 * Change Record   :
 *
 * Version	Author/Date		Description of changes
 * -------  ---------------	----------------------
 * 01.01	HVE/5-AUg 2025	Initial release
 * 01.02    HVE/9-Aug-2025  overloaded the numeric_limits<float128> to support
 *
 * End of Change Record
 * --------------------------------------------------------------------------
*/

/* define version string */
static char _VFLOAT128_[] = "@(#)float128.h 01.02 -- Copyright (C) Henrik Vestermark";

#pragma once
#include "uint128.h"  // float128 run on top of the uint128 existing class
#include "int128.h"

#include <string>
#include <cstring>
#include <cctype>
#include <stdexcept>
#include <sstream>
#include <iomanip>
#include <iostream>

/// @brief Floating-point classification codes, matching std::fpclassify.
/*
enum float_class_t {
    FP_ZERO = 0,       ///< Zero (positive or negative)
    FP_SUBNORMAL = 1,  ///< Subnormal (denormal) numbers
    FP_NORMAL = 2,     ///< Normalized floating-point numbers
    FP_INFINITE = 3,   ///< Positive or negative infinity
    FP_NAN = 4         ///< Not-a-Number
};
*/

class float128 {
private:
    // IEEE 754 binary128 Format(128 - bit Float)
    // Total size : 128 bits
    // Sign bit : 1 bit
    // Exponent : 15 bits
    // Significand(fraction / mantissa) : 112 bits
    // Of which 113 bits are significant due to the implicit leading 1 in normalized numbers
    // | Bits       | Field | Description                                |
    // | -----------| --------------| -----------------------------------|
    // | 127        | Sign(S)       | 0 = positive, 1 = negative         |
    // | 112-126    | Exponent(E)   | Biased exponent with bias = 16383  |
    // | 0-111      | Fraction(F)   | Fractional part of the significand |

    uint128 bits;

    // Convert to double (approximate)
    /// @brief Converts the float128 value to a double (approximate).
    ///
    /// This method handles special values (NaN, Inf, Zero) and approximates
    /// normal/subnormal float128 values using the top 53 bits of the significand.
    ///
    /// @return Closest representable double.
    double to_double() const {
        uint64_t result_bits = 0;

        // Extract sign
        bool sign = uint64_t(bits >> 127) != 0;
        if (sign)
            result_bits |= (1ULL << 63);

        // Extract exponent and fraction
        uint16_t exp_q128 = uint16_t(bits >> 112) & 0x7FFF;
        uint128 frac_q128 = bits & ((uint128(1) << 112) - uint128(1));

        if (exp_q128 == 0x7FFF) {
            // NaN or Inf
            if (frac_q128 == uint128(0)) {
                result_bits |= (0x7FFULL << 52); // Inf
            }
            else {
                result_bits |= (0x7FFULL << 52) | 1; // Quiet NaN
            }
            double result;
            std::memcpy(&result, &result_bits, sizeof(double));
            return result;
        }

        if (exp_q128 == 0 && frac_q128 == uint128(0)) {
            // Zero
            double result;
            std::memcpy(&result, &result_bits, sizeof(double));
            return result;
        }

        // Handle normalized and subnormal numbers
        int64_t exp = int64_t(exp_q128) - 16383 + 1023;

        uint128 sig = frac_q128;
        if (exp_q128 != 0)
            sig |= (uint128(1) << 112); // restore implicit 1

        // Align to 53 bits (1 + 52), round-down (truncation)
        sig >>= (112 - 52);
        uint64_t frac = static_cast<uint64_t>(sig & uint128((1ULL << 52) - 1));

        if (exp <= 0) {
            // Underflow to subnormal or zero
            if (exp < -52) {
                frac = 0; // too small, flush to zero
            }
            else {
                frac >>= (-exp + 1);
            }
            exp = 0;
        }
        else if (exp >= 0x7FF) {
            // Overflow to Inf
            result_bits |= (0x7FFULL << 52);
            frac = 0;
        }

        result_bits |= (uint64_t(exp) & 0x7FF) << 52;
        result_bits |= frac;

        double result;
        std::memcpy(&result, &result_bits, sizeof(double));
        return result;
    }
  
    /// @brief Convert to uint128 by truncation (no-throw, saturating).
    /// @details
    ///   Truncates toward zero.  
    ///   NaN/+-Inf -> 0.  
    ///   Negative -> 0.  
    ///   Overflow clamps to UINT128_MAX.
    /// @return Unsigned 128-bit integer result.
    uint128 to_uint128() const noexcept {
        // Special cases
        if (is_nan() || is_inf() || is_zero()) return uint128(0);
        if (sign()) return uint128(0);  // negative -> 0

        const uint16_t eb = exponent();                 // raw exponent field
        int64_t e;                                      // unbiased exponent
        const uint128 frac = bits & FRACTION_MASK;

        uint128 sig;                                     // 113-bit integer significand
        if (eb == 0) {                                   // subnormal
            // no implicit 1; effective exponent is 1 - bias
            sig = frac;
            e = 1 - EXPONENT_BIAS;
        }
        else {                                         // normal
            sig = frac | IMPLICIT_ONE;                   // add hidden bit
            e = int64_t(eb) - EXPONENT_BIAS;
        }

        if (e < 0) return uint128(0);                    // |x| < 1 -> 0 (truncation toward zero)
        if (e > 127) return std::numeric_limits<uint128>::max(); // overflow -> clamp

        if (e >= FRACTION_BITS) {
            const int sh = int(e - FRACTION_BITS);       // 0..15 when e<=127
            return sig << sh;                            // fits in 128 bits
        }
        else {
            return sig >> int(FRACTION_BITS - e);
        }
    }

    /// @brief Convert to int128 by truncation (no-throw, saturating).
    /// @details
    ///  • Truncates toward zero.  
    ///  • NaN/+-Inf -> 0.  
    ///  • Positive overflow clamps to INT128_MAX.  
    ///  • Negative overflow clamps to INT128_MIN (exact ?2^127 maps to INT128_MIN).
    /// @return Signed 128-bit integer result.
    int128 to_int128() const noexcept {
        // Special cases
        if (is_nan() || is_inf() || is_zero()) return int128(0);

        const bool neg = sign();
        const uint16_t eb = exponent();                 // raw exponent field
        const uint128 frac = bits & FRACTION_MASK;

        // Build integer significand and unbiased exponent
        uint128 sig;
        int64_t e;
        if (eb == 0) {                                  // subnormal: no hidden 1
            sig = frac;
            e = 1 - EXPONENT_BIAS;
        }
        else {                                        // normal
            sig = frac | IMPLICIT_ONE;                  // 1.xxx in binary (113 bits)
            e = int64_t(eb) - EXPONENT_BIAS;
        }

        if (e < 0) return int128(0); // |x| < 1 -> 0

        // Handle gross overflow via exponent first (keeps logic simple / branch-free later)
        if (!neg) {
            if (e >= 127)  // any integer part >= 2^127 cannot be represented positively
                return std::numeric_limits<int128>::max();
        }
        else {
            if (e > 127)   // magnitude strictly greater than 2^127
                return std::numeric_limits<int128>::min();
            if (e == 127) {
                // Only exactly -2^127 is representable: that’s 1.0 * 2^127
                // i.e., normal with zero fraction: sig == IMPLICIT_ONE
                const bool is_exact_power = (eb != 0) && (frac == uint128(0));
                if (!is_exact_power) return std::numeric_limits<int128>::min();
                // fall through and compute mag == 2^127 precisely
            }
        }

        // Compute truncated integer magnitude
        uint128 mag;
        if (e >= FRACTION_BITS) {
            const int sh = int(e - FRACTION_BITS);      // with e<=127, sh in [0..15]
            mag = sig << sh;
        }
        else 
            mag = sig >> int(FRACTION_BITS - e);

        if (!neg) {
            // Positive: if top bit (2^127) is set, clamp to INT128_MAX
            if ((mag.high() & (1ULL << 63)) != 0)
                return std::numeric_limits<int128>::max();
            return int128(mag);
        }
        else {
            // Negative: allow exactly 2^127 -> INT128_MIN; larger magnitudes clamp
            const bool ge_2p127 = (mag.high() & (1ULL << 63)) != 0;
            if (ge_2p127) {
                // If strictly greater than 2^127, clamp; else exact INT128_MIN.
                const bool gt_2p127 = ((mag.high() & ~(1ULL << 63)) != 0) || (mag.low() != 0);
                if (gt_2p127) return std::numeric_limits<int128>::min();
                return std::numeric_limits<int128>::min(); // exact ?2^127
            }
            // Regular negative: return ?mag (two's complement)
            return int128(~mag + uint128(1));
        }
    }


public:

    // Constant
    static constexpr int EXPONENT_BITS = 15;
    static constexpr int FRACTION_BITS = 112;
    static constexpr int SIGN_BIT_POS = 127;
    static constexpr int EXPONENT_BIAS = 16383;

    static constexpr uint128 SIGN_BIT = uint128(0x8000000000000000ull, 0);      // bit 127
	static constexpr uint128 SIGN_MASK = uint128(0x8000000000000000ull, 0); // bit 127
    static constexpr uint128 EXPONENT_MASK = uint128(0x7FFF000000000000ull, 0); // bits 126-112
    static constexpr uint128 FRACTION_MASK = uint128(0x0000FFFFFFFFFFFF, 0xffffffffffffffffull); // (1<<112)-1
    static constexpr uint128 IMPLICIT_ONE = uint128(0x0001000000000000ull, 0); // 1<<112

    // ----------------------------------------------------------------------
    // Constructors
    // ----------------------------------------------------------------------

    // Default constructor: 0.0
    explicit float128() : bits(0) {}

    // Special constructor
    explicit float128(const bool sign, const unsigned int expo, const uint128& fraction) {
        bits = (uint128(sign) << SIGN_BIT_POS) | (uint128(expo) << FRACTION_BITS) | fraction;
    }

    /// @brief Construct float128 from uint128.
    /// @param value The 128-bit unsigned integer to convert.
    explicit float128(const uint128& value) {
        if (value.is_zero()) {
            bits = uint128(0);
            return;
        }

        int msb = 0;
        for (int i = 127; i >= 0; --i) {
            if (((value >> i) & uint128(1)) != uint128(0)) {
                msb = i;
                break;
            }
        }

        int exponent = msb + EXPONENT_BIAS;
        uint128 fraction = (value << (FRACTION_BITS - msb)) & ((uint128(1) << FRACTION_BITS) - uint128(1));

        bits = (uint128(0) << SIGN_BIT_POS) |
            (uint128(exponent) << FRACTION_BITS) |
            fraction;
    }

    // Unsigned constructors
    explicit float128(unsigned char value) : float128(uint128(value)) {}
    explicit float128(unsigned short value) : float128(uint128(value)) {}
    explicit float128(unsigned int value) : float128(uint128(value)) {}
    explicit float128(unsigned long value) : float128(uint128(value)) {}
    explicit float128(unsigned long long value) : float128(uint128(value)) {}

    // Constructor from signed int128 
    explicit float128(const int128& value) {
        if (value.is_zero()) {
            bits = uint128(0);
            return;
        }

        const bool sign = value < int128(0);
        const uint128 abs_value = uint128( sign ? -value : value );

        // Find position of most significant bit
        int msb = 0;
        for (int i = 127; i >= 0; --i) {
            if (((abs_value >> i) & uint128(1)) != uint128(0)) {
                msb = i;
                break;
            }
        }

        int exponent = msb + EXPONENT_BIAS;
        uint128 fraction = (abs_value << (FRACTION_BITS - msb)) & ((uint128(1) << FRACTION_BITS) - uint128(1));

        bits = (uint128(sign) << SIGN_BIT_POS) |
            (uint128(exponent) << FRACTION_BITS) |
            fraction;
    }  
  
    // Unsigned constructors
    explicit float128(char value) : float128(int128(value)) {}
    explicit float128(short value) : float128(int128(value)) {}
    explicit float128(int value) : float128(int128(value)) {}
    explicit float128(long value) : float128(int128(value)) {}
    explicit float128(long long value) : float128(int128(value)) {}

    // Constructor from float
    explicit float128(float value) : float128(static_cast<double>(value)) {}  // delegate to double constructor

    // Constructor from double
    /// @brief Constructs a float128 from a double value.
    ///
    /// Handles all IEEE-754 cases: zero, normal, subnormal, inf, and NaN.
    /// This constructor unpacks the bits of the double, expands its 52-bit
    /// fraction to the 112-bit fraction of a binary128, while preserving value.
    ///
    /// @param value The double value to convert.
    explicit float128(double value) {
        // Handle signed zero
        if (value == 0.0) {
            bits = uint128(0);
            return;
        }

        // Decode double bits
        uint64_t d_bits;
        std::memcpy(&d_bits, &value, sizeof(double));

        bool sign = (d_bits >> 63) & 1;
        int64_t exponent = (d_bits >> 52) & 0x7FF;
        uint64_t fraction = d_bits & ((uint64_t(1) << 52) - 1);

        // Handle special cases: NaN or Infinity
        if (exponent == 0x7FF) {
            uint128 exp_bits = uint128(0x7FFF) << 112; // All 1s exponent (binary128)
            uint128 frac_bits = (fraction != 0) ? uint128(1) : uint128(0); // basic quiet NaN
            bits = (uint128(sign) << 127) | exp_bits | frac_bits;
            return;
        }

        // Handle denormal double (subnormal)
        bool is_subnormal = (exponent == 0);
        uint128 significand;

        if (!is_subnormal) {
            // Normal double: add implicit leading 1 bit
            significand = (uint128(1) << 52) | uint128(fraction); // now 53 bits
            exponent = exponent - 1023 + EXPONENT_BIAS;
        }
        else {
            // Subnormal: no implicit 1
            significand = uint128(fraction);
            exponent = 1 - 1023 + EXPONENT_BIAS; // biased exponent for subnormals
        }

        // Shift to align 53-bit significand into 112-bit float128 fraction field
        significand <<= (112 - 52); // result now has most significant bit at bit 111
        // Remove the implicit leading 1 (it's not stored in binary128)
        significand &= ((uint128(1) << 112) - uint128(1));

        // Final encoding (note: we do not store the implicit 1 for float128 either)
        bits = (uint128(sign) << 127) |
            (uint128(exponent) << 112) |
            (significand & FRACTION_MASK);// ((uint128(1) << 112) - 1)); // keep only low 112 bits
    }

    /// @brief Constructs a float128 from a decimal string representation.
    ///
    /// @param str A valid string representing a decimal value, e.g., "3.14", "-2.5e+10", "inf", "NaN".
    /// @throws std::invalid_argument If the string is not a valid floating-point value
    /// Constructor from decimal string
    explicit float128(const std::string& str) {
        // Handle special cases
        std::string s = str;
        while (!s.empty() && std::isspace(s.front())) s.erase(s.begin());
        while (!s.empty() && std::isspace(s.back())) s.pop_back();
        if (s.empty()) throw std::invalid_argument("empty string");

        bool sign = false;
        size_t pos = 0;

        if (s[pos] == '+') 
            pos++;
        else if (s[pos] == '-') {
            sign = true;
            pos++;
        }

        // Check for "inf" and "nan"
        std::string tail = s.substr(pos);
        for (auto& ch : tail) ch = std::tolower(ch);
        if (tail == "inf" || tail == "infinity") {
            *this = float128::infinity(sign);
            return;
        }
        if (tail == "nan") {
            *this = float128::nan();
            return;
        }

        // Parse digits and decimal point
        std::string digits;
        int decimal_pos = -1; // position of decimal point in digits
        bool found_digit = false;

        while (pos < s.size()) {
            char ch = s[pos];
            if (std::isdigit(ch)) {
                digits += ch;
                found_digit = true;
            }
            else if (ch == '.') {
                if (decimal_pos != -1)
                    throw std::invalid_argument("multiple decimal points");
                decimal_pos = int(digits.size());
            }
            else {
                break;
            }
            ++pos;
        }

        if (!found_digit)
            throw std::invalid_argument("no digits in number");

        // Parse optional exponent
        int dec_exp = 0;
        if (pos < s.size() && (s[pos] == 'e' || s[pos] == 'E')) {
            ++pos;
            bool exp_sign = false;
            if (s[pos] == '-') {
                exp_sign = true;
                ++pos;
            }
            else if (s[pos] == '+') {
                ++pos;
            }

            int exp_value = 0;
            while (pos < s.size() && std::isdigit(s[pos])) {
                exp_value = exp_value * 10 + (s[pos++] - '0');
                if (exp_value > 100000)
                    throw std::overflow_error("exponent too large");
            }
            dec_exp = exp_sign ? -exp_value : exp_value;
        }

        // Remove leading zeros
        size_t first_nonzero = digits.find_first_not_of('0');
        if (first_nonzero == std::string::npos) {
            *this = float128(sign ? "-0.0" : "0.0"); // reuse special case
            return;
        }
        digits = digits.substr(first_nonzero);
        if (decimal_pos != -1) decimal_pos -= int(first_nonzero);

        // Adjust exponent: move decimal point to end
        if (decimal_pos != -1)
            dec_exp -= int(digits.size()) - decimal_pos;

        // Convert to uint128 integer
        uint128 significand = uint128(0);
        for (char ch : digits) {
            significand = significand * uint128(10) + uint128(ch - '0');
        }

        // Estimate binary exponent
        int bin_exp = int(dec_exp * 3.32193); // approx log2(10)
        if (bin_exp < -16382 - 112) bin_exp = -16382 - 112;
        if (bin_exp > 16383) bin_exp = 16383;

        // Scale significand by 10^dec_exp
        if (dec_exp > 0) {
            for (int i = 0; i < dec_exp; ++i)
                significand = significand * 10;
        }
        else if (dec_exp < 0) {
            for (int i = 0; i < -dec_exp; ++i)
                significand = significand / 10;
        }

        // Normalize: shift significand to top 113 bits
        int shift = 0;
        while ((significand >> 112) == uint128(0)) {
            significand <<= 1;
            --bin_exp;
            ++shift;
            if (bin_exp < -16382 - 112) {
                *this = float128(sign ? "-0.0" : "0.0");
                return;
            }
        }

        // Round and mask
        uint128 frac_mask = (uint128(1) << 112) - uint128(1);
        uint128 fraction = significand & frac_mask;

        uint16_t biased_exp = uint16_t(bin_exp + EXPONENT_BIAS);
        if (biased_exp >= 0x7FFF) {
            *this = float128::infinity(sign);
            return;
        }

        bits = (uint128(sign) << 127) |
            (uint128(biased_exp) << 112) |
            fraction;
    }

    // Constructor from raw bits (for internal use)
    //explicit float128(const uint128& rawBits) : bits(rawBits) {}

	// ----------------------------------------------------------------------
    // Implicit/explicit conversion operators
    // ----------------------------------------------------------------------
    /// @brief Converts the float128 value to an unsigned 128-bit integer.
    /// 
    /// This method performs a conversion from float128 to uint128, truncating any
    /// fractional part (rounding toward zero). It handles both normalized and subnormal
    /// values, and accounts for the exponent range and binary fraction layout.
    ///
    /// @throws std::overflow_error if the value is NaN, infinite, or negative.
    /// @return The integer part of the float128 value as a uint128.
    /// 
    /// @note This function assumes that float128 has at most 113 bits of precision,
    /// which fits within uint128 for valid conversions. It will throw if the value
    /// is not safely representable as an unsigned integer.
    uint128 to_uint128_old() const {
        if (is_nan() || is_inf())
            return uint128(0); // mimic double -> int behavior for invalid input

        if (uint64_t(bits >> 127) != 0)
            throw std::overflow_error("Negative float128 cannot be converted to uint128");

        uint16_t exponent_bits = exponent(); // uint16_t((bits >> 112) & 0x7FFF);
        int64_t exponent = int64_t(exponent_bits) - EXPONENT_BIAS;

        if (exponent < 0)   // magnitude < 1 -> truncation to zero
            return uint128(0);

        uint128 fraction = bits & ((uint128(1) << 112) - uint128(1));
        uint128 significand = fraction | (uint128(1) << 112);  // implicit 1

        if (exponent > 112) {
            uint128 result = significand << int(exponent - 112ul);
            return result;
        }
        else {
            return significand >> int(112l - exponent);
        }
    }

    /// @brief Converts the float128 value to a signed 128-bit integer (int128).
    ///
    /// Converts the value by truncating any fractional part (rounding toward zero),
    /// and converting the result to a signed two's complement 128-bit integer.
    /// Handles subnormal, normal, and special cases.
    ///
    /// @throws std::overflow_error if the value is NaN, Inf, or exceeds int128 range.
    /// @return A signed 128-bit integer with the truncated value.
    int128 to_int128_old() const {
        if (is_nan() || is_inf())
            return int128(0); // mimic double -> int behavior for invalid input

        uint16_t exponent_bits = exponent(); // uint16_t((bits >> 112) & 0x7FFF);
        int64_t exponent = int64_t(exponent_bits) - EXPONENT_BIAS;

        if (exponent < 0)
            return int128(0);  // magnitude < 1 -> truncation to zero

        // Extract significand with implicit 1
        uint128 fraction = bits & ((uint128(1) << 112) - uint128(1));
        uint128 significand = fraction | (uint128(1) << 112);

        uint128 int_part;
        if (exponent > 112) {
            int_part = significand << int(exponent - 112);
        }
        else {
            int_part = significand >> int(112 - exponent);
        }

        return sign() ? int128(~int_part + uint128(1)) : int128(int_part);
    }

    explicit operator char() const { return static_cast<char>(this->to_double()); }
    explicit operator short() const { return static_cast<short>(this->to_double()); }
    explicit operator int() const { return static_cast<int>(this->to_double()); }
    explicit operator long() const { return static_cast<long>(this->to_double()); }
    explicit operator long long() const { return static_cast<long long>(this->to_double()); }
    explicit operator unsigned char() const { return static_cast<unsigned char>(this->to_uint128()); }
    explicit operator unsigned short() const { return static_cast<unsigned short>(this->to_uint128()); }
    explicit operator unsigned int() const { return static_cast<unsigned int>(this->to_uint128()); }
    explicit operator unsigned long() const { return static_cast<unsigned long>(this->to_uint128()); }
    explicit operator unsigned long long() const { return static_cast<unsigned long long>(this->to_uint128()); }
    explicit operator float() const { return static_cast<float>(this->to_double()); }
    explicit operator double() const { return static_cast<double>(this->to_double()); }
	explicit operator uint128() const { return this->to_uint128(); }
    explicit operator int128() const { return this->to_int128(); }

    // --------------------------------------------------------------------
    // Special constant
    // --------------------------------------------------------------------

    /// @brief Returns a float128 representation of quiet NaN (Not-a-Number).
    ///
    /// Constructs a quiet NaN value according to the IEEE-754 binary128 format:
    /// - Exponent field: all 1s (0x7FFF)
    /// - Fraction field: non-zero (typically with MSB 0 for quiet NaN)
    ///
    /// @return A float128 representing a quiet NaN.
    ///
    /// @note By convention, the least significant bit of the fraction is set to 1.
    ///       Sign bit is zero (positive NaN), but sign is ignored for NaN values.
    /// @see is_nan()
    static float128 nan() {
        return float128(false, 0x7FFF, uint128(1)); // quiet NaN
    }

    /// @brief Returns a float128 representation of positive or negative infinity.
    /// @param sign The sign of the infinity (false = +inf, true = -inf).
    /// @return A float128 representing +inf or -inf.
    static float128 infinity(bool sign) {
        return float128(sign, 0x7FFF, uint128(0));  // exponent = all 1s, fraction = 0
    }
    /// @brief Returns a float128 representation of positive or negative infinity.
    /// @return A float128 representing +inf or -inf.
    static float128 infinity() {
        return float128(false, 0x7FFF, uint128(0));  // exponent = all 1s, fraction = 0
    }

    static const float128 FLOAT128_MAX;
    static const float128 FLOAT128_MIN;
    static const float128 FLOAT128_EPSILON;


    // --------------------------------------------------------------------
	// Arithmetic operators for float128
    // --------------------------------------------------------------------
    /// @brief Unary plus operator.
    /// @return A copy of the current float128 value (no change).
    ///
    /// @note This is a no-op that returns *this unchanged. Useful for generic code that applies unary `+`.
    float128 operator+() const {
        return *this;
    }

    /// @brief Unary minus operator (negation).
    /// @return A float128 with the same magnitude but flipped sign.
    ///
    /// @note Flips the sign bit of the float128 value using XOR.
    ///       This handles all values including +-0, Inf, and NaN correctly.
    float128 operator-() const {
        return float128(!sign(), exponent(), mantissa()); // Flip sign bit
    }

    ///
    ///@brief Adds two float128 values using IEEE-754 binary128 semantics.
	///  
    /// This method performs normalized floating-point addition, including:
    /// - Exponent alignment
    /// - Sign-aware addition or subtraction of significands
    /// - Normalization and rounding of the result
    /// - Special case handling for zeros, infinities, and NaNs
    ///
    /// @param rhs The right-hand side operand to add.
    /// @return A new float128 representing the sum of *this and rhs.
    ///
    /// @note Handles edge cases:
    /// - NaN + x = NaN
    /// - Inf + Inf = Inf (same sign), Inf +-Inf = NaN
    /// - 0 + x = x
    /// - Subnormals and rounding are handled to limited precision (exact rounding mode TBD).
    ///
    float128 operator+(const float128& rhs) const {
        // Check for NaN
        if (this->is_nan() || rhs.is_nan())
            return nan();

        // Check for Inf
        bool is_inf_a = this->is_inf();
        bool is_inf_b = rhs.is_inf();

        if (is_inf_a && is_inf_b) {
            // Opposite signs: Inf +-Inf = NaN
            if (((bits >> 127) & uint128(1)) != ((rhs.bits >> 127) & uint128(1)))
                return nan();
            return *this; // same sign inf
        }

        if (is_inf_a) return *this;
        if (is_inf_b) return rhs;

        // Check for zero
        if (this->is_zero()) return rhs;
        if (rhs.is_zero()) return *this;

        // Extract sign, exponent, and fraction
        bool sign_a = sign(); //  bool(unsigned int(bits >> 127) & 1);
        bool sign_b = rhs.sign(); // bool(unsigned int(rhs.bits >> 127) & 1);

        uint16_t exp_a = exponent(); // uint16_t((bits >> 112) & 0x7FFF);
        uint16_t exp_b = rhs.exponent(); // uint16_t((rhs.bits >> 112) & 0x7FFF);

        uint128 frac_a = bits & FRACTION_MASK;
        uint128 frac_b = rhs.bits & FRACTION_MASK;

        if (exp_a != 0) frac_a |= IMPLICIT_ONE;
        if (exp_b != 0) frac_b |= IMPLICIT_ONE;

        // Align exponents
        int exp_diff = int(exp_a) - int(exp_b);
        if (exp_diff > 0) {
            frac_b >>= exp_diff;
            exp_b = exp_a;
        }
        else if (exp_diff < 0) {
            frac_a >>= -exp_diff;
            exp_a = exp_b;
        }

        // Add or subtract based on sign
        uint128 result_frac;
        bool result_sign;

        if (sign_a == sign_b) {
            result_frac = frac_a + frac_b;
            result_sign = sign_a;
        }
        else {
            if (frac_a >= frac_b) {
                result_frac = frac_a - frac_b;
                result_sign = sign_a;
            }
            else {
                result_frac = frac_b - frac_a;
                result_sign = sign_b;
            }
        }

        // Handle result zero
        if (result_frac == uint128(0))
            return float128(result_sign,0,uint128(0));

        // Normalize
        uint16_t result_exp = exp_a;
        if ((result_frac >> (112 + 1)) != uint128(0)) {
            result_frac >>= 1;
            ++result_exp;
        }
        while ((result_frac >> 112) == uint128(0)) {
            result_frac <<= 1;
            --result_exp;
        }

        // Remove implicit bit
        result_frac &= FRACTION_MASK;
        return float128(result_sign, result_exp, result_frac);
    }

    /// @brief Subtracts one float128 value from another using IEEE-754 binary128 semantics.
    ///
    /// Computes the result of *this - rhs by negating the sign of rhs and delegating
    /// to operator+. This preserves all the special case handling of addition.
    ///
    /// @param rhs The right-hand side operand to subtract.
    /// @return A new float128 representing (*this - rhs).
    ///
    /// @note Mathematically equivalent to: *this + (-rhs)
    /// @see operator+
    /// 
    float128 operator-(const float128& rhs) const { return *this + rhs.negated(); }

    /// @brief Multiplies two float128 values using IEEE-754 binary128 semantics.
    ///
    /// Performs normalized floating-point multiplication, including:
    /// - Exponent addition
    /// - Significand multiplication (full-precision)
    /// - Normalization and rounding of the result
    /// - Special case handling for zeros, infinities, and NaNs
    ///
    /// @param rhs The right-hand side operand to multiply.
    /// @return A new float128 representing (*this * rhs).
    ///
    /// @note Handles all IEEE-754 edge cases:
    /// - NaN * x = NaN
    /// - 0 * Inf = NaN
    /// - Inf * finite = +-Inf
    /// - 0 * finite = +-0
    /// - Normalizes denormals if needed
    float128 float128::operator*(const float128& rhs) const {
        // Handle NaNs
        if (this->is_nan() || rhs.is_nan())
            return float128::nan();

        bool sign_a = sign(); // static_cast<unsigned int>(bits >> 127) & 1;
        bool sign_b = rhs.sign(); // static_cast<unsigned int>(rhs.bits >> 127) & 1;
        bool result_sign = sign_a ^ sign_b;

        // Handle Inf * 0 = NaN
        if ((this->is_inf() && rhs.is_zero()) || (this->is_zero() && rhs.is_inf()))
            return float128::nan();

        // Handle Inf * anything = Inf
        if (this->is_inf() || rhs.is_inf())
            return float128::infinity(result_sign);

        // Handle 0 * anything = 0
        if (this->is_zero() || rhs.is_zero())
            return float128(result_sign, 0, uint128(0)); // signed 0

        // Extract components
        uint16_t exp_a = exponent();        // uint16_t((bits >> 112) & 0x7FFF);
        uint16_t exp_b = rhs.exponent();    // uint16_t((rhs.bits >> 112) & 0x7FFF);

        uint128 frac_a = bits & FRACTION_MASK;
        uint128 frac_b = rhs.bits & FRACTION_MASK;
        // --- POWER-OF-TWO FAST PATH ---
        // A float128 is an exact power-of-two iff it's normalized (ea!=0)
        // and its fraction bits are zero.
        bool a_is_pow2 = (exp_a != 0) && (frac_a == uint128(0));
        bool b_is_pow2 = (exp_b != 0) && (frac_b == uint128(0));
        if (a_is_pow2 || b_is_pow2) {
            // If both are powers-of-two, result is also a power-of-two
            if (a_is_pow2 && b_is_pow2) 
                // sum exponents, drop bias once
                return float128(result_sign, exp_a + exp_b - EXPONENT_BIAS, uint128(0));
            
            // exactly one is pow2, the other is general
            const float128& P = a_is_pow2 ? *this : rhs;
            uint16_t       eP = a_is_pow2 ? exp_b : exp_a;
            uint128      fP = a_is_pow2 ? frac_b : frac_a;
            bool        sP = a_is_pow2 ? sign_b : sign_a;

            // restore implicit bit if normalized
            if (eP != 0) fP |= IMPLICIT_ONE;
            else          eP = 1; // denormal treated as exp=1

            // new exponent is P's exponent plus the power_of_two exponent minus bias
            uint16_t re = uint16_t(eP + (a_is_pow2 ? (exp_a - EXPONENT_BIAS)
                : (exp_b - EXPONENT_BIAS)));
            // strip implicit bit back off for storage
            uint128 rf = (re == 0 ? fP  // still subnormal
                : (fP & FRACTION_MASK));

            return float128(result_sign, re, rf);
        }
        // --- END FAST PATH ---

        // Restore implicit 1 for normalized numbers
        if (exp_a != 0) frac_a |= IMPLICIT_ONE; // (uint128(1) << 112);
        else exp_a = 1; // denormal treated as exponent 1

        if (exp_b != 0) frac_b |= IMPLICIT_ONE;// (uint128(1) << 112);
        else exp_b = 1;

        // Multiply significands: 113 bits*113 bits = up to 226 bits
        // Split multiplication into high and low limbs using uint128
        uint128 hi, lo;
        multiply_128x128(frac_a, frac_b, hi, lo);  // Auxillary function to the uint128 class

        // Result is in (hi || lo), top 113 bits are most significant
        uint128 combined = (hi << 15) | (lo >> 113);

        // Normalize result
        uint16_t result_exp = exp_a + exp_b - EXPONENT_BIAS+1;

        // Check if we have a 114-bit result (bit 113 set)
        if ((combined & (uint128(1) << 113)) != uint128(0))
        {
            // Need to shift right by 1 and increment exponent
            combined >>= 1;
            result_exp++;
        }
        // If bit 112 is not set, we need to shift left (denormal case)
        else if ((combined & IMPLICIT_ONE) == uint128(0)) {
            while ((combined & IMPLICIT_ONE) == uint128(0)) {
                combined <<= 1;
                result_exp--;
            }
        }

        // Strip implicit 1
        uint128 result_frac = combined & FRACTION_MASK; // ((uint128(1) << 112) - 1);

        // Pack final bits
        return float128(result_sign, result_exp, result_frac);
    }

    /// @brief Divides two float128 values using Newton-Raphson reciprocal approximation.
     ///
     /// Computes *this / rhs by calculating the reciprocal of rhs using Newton-Raphson iteration:
     ///    x_{n+1} = x_n * (2 - v * x_n)
     /// Then multiplies the result by *this.
     ///
     /// @param rhs The right-hand side (divisor).
     /// @return A float128 representing the quotient (*this / rhs).
     ///
     /// @note Special IEEE-754 edge cases are handled:
     /// - NaN / x = NaN
     /// - x / NaN = NaN
     /// - Inf / Inf = NaN
     /// - 0 / 0 = NaN
     /// - x / 0 = +-Inf
     /// - Inf / x = +-Inf
     /// - 0 / x = +-0
     ///
     /// @see to_double(), operator*(), is_nan(), is_inf(), is_zero()
    float128 float128::operator/(const float128& rhs) const {
        // Handle NaNs
        if (this->is_nan() || rhs.is_nan()) return float128::nan();

        // Handle 0 / 0, Inf / Inf
        if ((this->is_zero() && rhs.is_zero()) || (this->is_inf() && rhs.is_inf())) return float128::nan();

        // Handle x / 0 -> Inf
        if (rhs.is_zero()) return float128::infinity(sign() ^ rhs.sign());  // sign = a^b

        // Handle 0 / x -> 0
        if (this->is_zero()) return float128(!sign(),0, uint128(0)); // signed zero

        // Handle Inf / x -> Inf
        if (this->is_inf()) return float128::infinity(sign() ^ rhs.sign());

        // Handle x / Inf -> 0
        if (rhs.is_inf()) return float128(!sign(), 0, uint128(0)); // signed zero

        // Normalize rhs to v in [1, 2)
        int e = rhs.exponent() - float128::EXPONENT_BIAS;
        float128 v = rhs;
        v.exponent(float128::EXPONENT_BIAS);  // Set exponent to zero

        // Approximate 1/v
        float128 x = float128(1.0 / static_cast<double>(v));

        // Newton-Raphson: x_{n+1} = x_n * (2 - v * x_n) 3 times to get 
        // reuired accuracy for a 112 bit mantissa. 
        const float128 two(2);
        x = x * (two - v * x);
        x = x * (two - v * x);
        x = x * (two - v * x);

        // Rescale reciprocal to 1/rhs
        x.exponent(x.exponent() - e);

        // Final result: this * (1 / rhs)
        return (*this) * x;
    }
 
    // --------------------------------------------------------------------
    // Assignment operators +=, -=, *=, /=
    // --------------------------------------------------------------------
    /// @brief Adds another float128 value to this one.
    /// @param rhs The value to add.
    /// @return A reference to this object after addition.
    /// @see operator+()
    float128& operator+=(const float128& rhs) {
        *this = *this + rhs;
        return *this;
    }

    /// @brief Subtracts another float128 value from this one.
    /// @param rhs The value to subtract.
    /// @return A reference to this object after subtraction.
    /// @see operator-()
    float128& operator-=(const float128& rhs) {
        *this = *this - rhs;
        return *this;
    }

    /// @brief Multiplies this float128 value by another.
    /// @param rhs The value to multiply with.
    /// @return A reference to this object after multiplication.
    /// @see operator*()
    float128& operator*=(const float128& rhs) {
        *this = *this * rhs;
        return *this;
    }

    /// @brief Divides this float128 value by another using Newton-Raphson approximation.
    /// @param rhs The divisor.
    /// @return A reference to this object after division.
    /// @see operator/()
    float128& operator/=(const float128& rhs) {
        *this = *this / rhs;
        return *this;
    }

    // --------------------------------------------------------------------
    // Comparison operators
    // --------------------------------------------------------------------

    /// @brief Equality comparison (==) for float128 values.
    ///
    /// Compares two float128 numbers for equality, following IEEE-754 rules:
    /// - NaN == x returns false
    /// - +0 == -0 returns true
    /// - Inf == Inf (same sign) returns true
    ///
    /// @param rhs The right-hand side operand.
    /// @return true if the values are equal, false otherwise.
    bool operator==(const float128& rhs) const {
        if (this->is_nan() || rhs.is_nan()) return false;
        return bits == rhs.bits || (this->is_zero() && rhs.is_zero());
    }

    /// @brief Inequality comparison (!=) for float128 values.
    ///
    /// Returns true if the numbers are not equal. Returns true if either operand is NaN.
    ///
    /// @param rhs The right-hand side operand.
    /// @return true if the values are not equal, false otherwise.
    bool operator!=(const float128& rhs) const {
        return !(*this == rhs);
    }

    /// @brief Less-than comparison (<) for float128 values.
    ///
    /// Compares magnitudes and signs, handling special cases:
    /// - NaN < x returns false
    /// - Inf is greater than all finite values
    ///
    /// @param rhs The right-hand side operand.
    /// @return true if *this is less than rhs, false otherwise.
    bool operator<(const float128& rhs) const {
        if (this->is_nan() || rhs.is_nan()) return false;

        // Handle zero sign asymmetry
        if (this->is_zero() && rhs.is_zero()) return false;

        bool sign_a = sign(); // unsigned int(bits >> 127) & 1;
        bool sign_b = rhs.sign(); // unsigned int(rhs.bits >> 127) & 1;

        if (sign_a != sign_b)
            return sign_a;  // if *this is negative and rhs is positive

        if (!sign_a)  // both positive
            return bits < rhs.bits;
        else          // both negative
            return rhs.bits < bits;
    }

    /// @brief Less-than or equal comparison (<=) for float128 values.
    ///
    /// @param rhs The right-hand side operand.
    /// @return true if *this is less than or equal to rhs.
    bool operator<=(const float128& rhs) const {
        return *this < rhs || *this == rhs;
    }

    /// @brief Greater-than comparison (>) for float128 values.
    ///
    /// @param rhs The right-hand side operand.
    /// @return true if *this is greater than rhs.
    bool operator>(const float128& rhs) const {
        return !(*this <= rhs);
    }

    /// @brief Greater-than or equal comparison (>=) for float128 values.
    ///
    /// @param rhs The right-hand side operand.
    /// @return true if *this is greater than or equal to rhs.
    bool operator>=(const float128& rhs) const {
        return !(*this < rhs);
    }

    // Helpers
        // Return the sign as a boolean value. True==-, false==+
    bool sign() const {
        return (bits.high() & SIGN_BIT.high() ? true : false);  // Extract bit 63 of the high word (bit 127 overall)
    }

    // Return the exponent as is (not bias adjusted)
    int exponent() const {
        // Extract bits 126-112 from the high word (bits 62-48 of high 64-bit word)
        int exp_bits = int(bits.high() >> 48) & 0x7FFF;
        return exp_bits;
    }

    /// @brief Sets the biased exponent of the float128 value in-place.
    /// @param biased_exponent The 15-bit biased exponent to set.
    int exponent(uint16_t biased_exponent) {
        bits &= ~EXPONENT_MASK;            // Clear existing exponent bits
        bits |= (uint128(biased_exponent) << 112);      // Set new biased exponent
        return biased_exponent;
    }


    // Return the significant (mantissa)
    uint128 mantissa() const {
        // Extract the fraction bits and add implicit leading 1 if normalized
        uint128 frac = bits & FRACTION_MASK;
        return frac;
    }

    /// @brief Returns the negated version of this float128 value.
    ///
    /// Flips the sign bit of the number without changing its magnitude.
    /// Works for all IEEE-754 values, including =-0, +-Inf, and NaN.
    ///
    /// @return A float128 with the same magnitude but opposite sign.
    ///
    /// @note This does not perform arithmetic negation; it simply toggles the sign bit.
    /// @see operator-()
    float128 negated() const {
        return float128(!sign(), exponent(), mantissa());
    }

    /// @brief Returns the absolute value of the current float128 number.
    /// @return A new float128 with the sign bit cleared.
    float128 abs() const {
        return float128(false, exponent(), mantissa());
    }

    /// @brief Checks whether the float128 value represents positive or negative infinity.
    ///
    /// @return true if the value is +Inf or -Inf, false otherwise.
    ///
    /// @note A float128 is infinity if its exponent is all 1s (0x7FFF) and the fraction is 0.
    /// @see infinity()
    bool is_inf() const {
        return exponent() /*((bits >> 112) & 0x7FFF)*/ == 0x7FFF &&
            (bits & FRACTION_MASK)/*((uint128(1) << 112) - 1))*/ == uint128(0);
    }

    /// @brief Checks whether the float128 value is exactly +-0.
    ///
    /// @return true if the value is +0 or -0, false otherwise.
    ///
    /// @note This masks out the sign bit and checks if the remaining bits are zero.
    ///       In IEEE-754, +0 and -0 compare equal but have different sign bits.
    /// @see operator==()
    bool is_zero() const {
        return (bits & ~SIGN_BIT) == uint128(0); // (uint128(1) << 127)) == 0;
    }

    /// @brief Checks whether the float128 value is a quiet or signaling NaN (Not-a-Number).
    ///
    /// @return true if the value is NaN, false otherwise.
    ///
    /// @note A float128 is NaN if its exponent is all 1s (0x7FFF) and its fraction is nonzero.
    ///       Quiet vs signaling NaNs can be distinguished by the MSB of the fraction, but
    ///       this method treats both as NaN.
    /// @see nan()
    bool is_nan() const {
        return exponent() == 0x7FFF && (bits & FRACTION_MASK) != uint128(0);
    }

    /// @brief Checks whether the float128 value is a subnormal (denormal) number.
    ///
    /// @return true if the value is subnormal, false otherwise.
    ///
    /// @note Subnormal numbers have:
    /// - Exponent == 0
    /// - Fraction != 0
    ///
    /// These represent values very close to zero with reduced precision,
    /// and are handled specially in IEEE-754.
    bool is_subnormal() const {
        uint16_t expo = exponent(); // uint16_t((bits >> 112) & 0x7FFF);
        uint128 fraction = bits & FRACTION_MASK; // ((uint128(1) << 112) - 1);
        return (expo == 0) && (fraction != uint128(0));
    }

    /// @brief Checks whether the float128 value is a normalized floating-point number.
    ///
    /// @return true if the value is a normalized number, false otherwise.
    ///
    /// @note A float128 is considered normal if:
    /// - Exponent is between 1 and 0x7FFE
    /// - Fraction is arbitrary
    ///
    /// This excludes NaNs, infinities, zeros, and subnormals.
    bool is_normal() const {
        uint16_t expo = exponent();// uint16_t((bits >> 112) & 0x7FFF);
        return (expo != 0) && (expo != 0x7FFF);
    }

    /// @brief Checks whether the float128 value is finite (not NaN or infinity).
    ///
    /// A value is finite if it is:
    /// - A normal number (exponent in 1..0x7FFE), or
    /// - A subnormal number (exponent == 0)
    ///
    /// @return true if the value is finite, false if it's NaN or infinity.
    ///
    /// @see is_inf(), is_nan(), classify()
    bool is_finite() const {
        uint16_t expo = exponent(); // uint16_t((bits >> 112) & 0x7FFF);
        return expo != 0x7FFF;
    }

    void float128::extract_components(bool& negative, int64_t& exponent, uint128& significand) const {
        negative = sign(); // = bool(unsigned int(bits >> 127));
        uint16_t exp_bits = uint16_t(unsigned int(bits >> 112) & 0x7FFF);
        significand = bits & ((uint128(1) << 112) - uint128(1));

        if (exp_bits == 0) {
            exponent = 1 - EXPONENT_BIAS;
        }
        else {
            significand |= uint128(1) << 112; // implicit leading 1
            exponent = int64_t(exp_bits) - EXPONENT_BIAS;
        }
    }

    /// @brief Converts the float128 value to a full-precision decimal string.
    ///
    /// This implementation uses float128 arithmetic only (no uint128 multiprecision),
    /// producing a scientific decimal string such as "1.23456e+5".
    /// Handles special cases like zero, inf, nan.
    /// This version prints up to 34 significant digits (sufficient for round-tripping).
    ///
    /// @return A string in the format "[sign]digit[.digits]e[exp]"
    std::string float128::toString() const {
        // Handle special cases
        if (is_nan()) return "NaN";
        if (is_inf()) return int(bits >> 127) ? "-inf" : "inf";
        if (is_zero()) return int(bits >> 127) ? "-0" : "0";

        // Work on positive value for digit extraction
        float128 val = (*this);
        bool negative = sign(); // = (bits >> 127) != 0;
        if (negative)
            val = -val;

        // Normalize: scale to [1.0, 10.0)
        int decimal_exp = 0;
        float128 ten(10u);
        while (val >= ten) {
            val = val / ten;
            ++decimal_exp;
        }
        while (val < float128(1.0)) {
            val = val * ten;
            --decimal_exp;
        }

        // Extract digits
        std::string digits;
        constexpr int max_digits = 34;
        for (int i = 0; i < max_digits; ++i) {
            int d = static_cast<int>(val);  // integer part
            digits += char('0' + d);
            val = (val - float128(d)) * ten;
        }

        // Remove trailing zeros from fractional digits
        while (digits.size() > 1 && digits.back() == '0') {
            digits.pop_back();
        }

        // Format result
        std::ostringstream oss;
        if (negative) oss << '-';
        oss << digits[0];
        if (digits.size() > 1)
            oss << '.' << digits.substr(1);
        oss << 'e' << std::showpos << decimal_exp;

        return oss.str();
    }

    /// @brief Stream insertion operator for float128 (output).
    ///
    /// Enables usage of float128 with std::ostream, such as:
    ///     std::cout << x;
    ///     std::stringstream ss; ss << x;
    ///
    /// @param os The output stream.
    /// @param value The float128 value to output.
    /// @return A reference to the output stream.
    friend std::ostream& operator<<(std::ostream& os, const float128& value) {
        return os << value.toString();
    }

    // --------------------------------------------------------------------
    // Input/Output
    // --------------------------------------------------------------------

    /// @brief Stream extraction operator for float128 (input).
    ///
    /// Enables usage of float128 with std::istream, such as:
    ///     std::cin >> x;
    ///     std::stringstream ss("3.14"); ss >> x;
    ///
    /// @param is The input stream.
    /// @param value The float128 to assign to.
    /// @return A reference to the input stream.
    friend std::istream& operator>>(std::istream& is, float128& value) {
        std::string token;
        is >> token;  // Read next word from stream

        try {
            value = float128(token);  // You must support float128(string)
        }
        catch (...) {
            is.setstate(std::ios::failbit);  // mark stream as failed
        }

        return is;
    }
};

/// @brief Maximum finite representable float128 value.
/// Exponent is 0x7FFE, fraction is all 1s (112 bits).
static const float128 FLOAT128_MAX = float128(
    false,                       // sign
    0x7FFE,                      // biased exponent
    (uint128(1) << 112) - uint128(1)      // max significand
);

/// @brief Minimum positive normalized float128 value.
/// Exponent is 1, fraction is zero (implicit 1).
static const float128 FLOAT128_MIN = float128(
    false,                       // sign
    1,                           // biased exponent for smallest normalized value
    uint128(0)                   // no fraction
);

static const float128 FLOAT128_EPSILON = float128(false, float128::EXPONENT_BIAS - 112, uint128(0));

// pi = 3.141592653589793238462643383279502884197169399375105820974944...
static const float128 FLOAT128_PI = float128(
    false,
    1 + float128::EXPONENT_BIAS,
    uint128(0x921FB54442D1, 0x8469898CC51701B8)
);

// ln(2) = 0.6931471805599453094172321214581765680755...
static const float128 FLOAT128_LN2 = float128(
    false,
    -1+float128::EXPONENT_BIAS,
    uint128(0x62E42FEFA39E, 0xF35793C7673007E5)
);

// ln(10) = 2.302585092994045684017991454684364207601101488628772976...
static const float128 FLOAT128_LN10 = float128(
    false,                      // Positive number
    1+float128::EXPONENT_BIAS,             // Biased exponent 
    uint128(0x26bb1bbb5551, 0x582dd4adac5705a4)

);

/// @brief High part of 1 / PI, top 113 bits.
/// Implicit 1 + fraction = 1.28BE60DB9391054A7F09D5F414C8B3FA (hex),
/// exponent = -2.
static const float128 INV_PI_HI = float128(
    false,                           // sign bit
    -2 + float128::EXPONENT_BIAS,      // biased exponent 
    uint128(0x45F306DC9C88, 0x2A53F84EAFA3EA69)   
);

/// @brief Low part of 1 / pi, next ~113 bits for extended precision.
/// These bits continue immediately after the 113 bits captured by INV_2PI_HI.
/// @brief Low part of 1/(pi), such that INV_PI_HI + INV_PI_LO == 1/(pi) to ~226 bits.
static const float128 INV_PI_LO = float128(
    true,                           // negative sign
    -115 + float128::EXPONENT_BIAS, // biased exponent 
    uint128(
        0x77036d8a5664, 0xf10e4107f9458eaf)
);

/// @brief High part of pi, top 113 bits.
/// Binary128: pi = 3.141592653589793238462643383279502884197169399375105820974944...
static const float128 PI_HI = float128(
    false,                         // sign = +
    1 + float128::EXPONENT_BIAS,   // biased exponent = 16385 (2^2)
    uint128(0x921FB54442D1, 0x8469898CC51701B8)
);

/// @brief Low part of pi, next ~113 bits for extended precision.
/// This accounts for the remaining error after subtracting PI_HI from full 226-bit pi.
static const float128 PI_LO = float128(
    false,
    -114 + float128::EXPONENT_BIAS,  // biased exponent = 16332 (~2^-51)
    uint128(0xcd129024e088, 0xa67cc74020bbea63)
);

/// @brief Computes the square root of a float128 value.
/// @param x The float128 input value.
/// @return An approximate square root of x using Newton-Raphson refinement.
inline float128 sqrt(const float128& x) {
    // Handle special cases
    if (x.is_nan()) return float128::nan();
    if (x.is_zero()) return x;
    if (x.is_inf()) return x;
    if (x < float128(0)) return float128::nan(); // sqrt(negative) = NaN
    if (x == float128(1)) return x;

    // extract exponent
    int expo = x.exponent() - float128::EXPONENT_BIAS;
    int sqrt_expo = expo / 2;
    float128 v = x;
    // normalize exponent to either zero (v range [1..2) or 1 making v range [1..4)
    v.exponent(expo - 2 * sqrt_expo + float128::EXPONENT_BIAS);
    // Initial guess from double precision
    double approx = std::sqrt(static_cast<double>(v));
    float128 y(approx);

    // Newton-Raphson: y = 0.5 * (y + v / y)
    const float128 half = float128(0.5);
    // Three iterations are enough for full float128 precision
    y = half * (y + v / y);
    y = half * (y + v / y);
    y = half * (y + v / y);

    // Restore the correct exponent
    y.exponent(y.exponent() + sqrt_expo);
    return y;
}

/// @brief Returns the absolute value of the float128 number.
/// @param x The input float128 value.
/// @return |x| (same as x if positive, negated if negative)
inline float128 abs(const float128& x) {
    return x.abs();
}

/// @brief Truncates the float128 value to its integral part (rounds toward zero).
/// @param x The input float128 value.
/// @return The truncated value.
inline float128 trunc(const float128& x) {
    if (x.is_nan() || x.is_inf() || x.is_zero())
        return x;

    int exp = x.exponent() - float128::EXPONENT_BIAS;
    if (exp < 0)
        return x.sign() ? float128(-0.0) : float128(0.0); // return float128(x.sign()); // abs(x) < 1 => truncated to 0

    if (exp >= 112)
        return x; // already integral

    uint128 mask = (uint128(1) << (112 - exp)) - uint128(1);
    uint128 frac = x.mantissa();
    uint128 new_frac = frac & ~mask;

    return float128(x.sign(), x.exponent(), new_frac);
}

/// @brief Rounds the float128 to the nearest integer (ties away from zero).
/// @param x The float128 number.
/// @return The nearest integer value of x as a float128.
inline float128 round(const float128& x) {
    if (x.is_nan() || x.is_inf() || x.is_zero())
        return x;

    if (x.sign())
        return trunc(x - float128(0.5));
    else
        return trunc(x + float128(0.5));
}

/// @brief Returns the smallest integer not less than x (rounds up).
/// @param x The float128 input.
/// @return The ceiling of x as a float128.
inline float128 ceil(const float128& x) {
    if (x.is_nan() || x.is_inf() || x.is_zero())
        return x;

    float128 t = trunc(x);
    return (x > t) ? t + float128(1) : t;
}

/// @brief Returns the largest integer not greater than x (rounds down).
/// @param x The float128 input.
/// @return The floor of x as a float128.
inline float128 floor(const float128& x) {
    if (x.is_nan() || x.is_inf() || x.is_zero())
        return x;

    float128 t = trunc(x);
    return (x < t) ? t - float128(1) : t;
}


/// @brief Multiplies the float128 value by 2 raised to the given exponent.
/// @param x The input float128 number.
/// @param exp The exponent to apply (x * 2^exp).
/// @return The result of scaling x by 2^exp.
inline float128 ldexp(const float128& x, int exp) {
    if (x.is_zero() || x.is_nan() || x.is_inf())
        return x;

    int raw_exp = x.exponent(); // unbiased exponent + 16383
    int new_exp = int64_t(raw_exp) + exp;

    if (new_exp <= 0) {
        // Underflow to subnormal or zero
        int shift = 1 - new_exp;
        uint128 frac = x.mantissa();
        if (x.is_normal()) {
            frac |= (uint128(1) << 112); // restore implicit 1
        }
        frac >>= shift;
        uint128 bits = (x.sign() ? (uint128(1) << 127) : uint128(0)) | frac;
        return float128(bits);
    }

    if (new_exp >= 0x7FFF) {
        // Overflow to infinity
        return float128::infinity(x.sign());
    }

    return float128(x.sign(), new_exp, x.mantissa());
}

/// @brief Decomposes the float128 number into a normalized fraction and binary exponent.
/// @param x The input float128 number.
/// @param exp Output parameter to receive the base-2 exponent.
/// @return A float128 y such that x = y * 2^(*exp) and 0.5 <= |y| < 1.0 (or 0 if x is zero).
inline float128 frexp(const float128& x, int* exp) {
    if (x.is_zero()) {
        *exp = 0;
        return x;
    }
    if (x.is_nan() || x.is_inf()) {
        *exp = 0;
        return x;
    }
    // Get the biased exponent and store unbiased version
    uint16_t biased = x.exponent();
    *exp = int(biased) - float128::EXPONENT_BIAS+1;

    // Return the same mantissa but with exponent set to bias - 1
    return float128(x.sign(), float128::EXPONENT_BIAS - 1, x.mantissa());
}

/// @brief Computes the floating-point remainder of x / y (fmod).
/// @param x Dividend (numerator).
/// @brief Computes the remainder of x divided by y (IEEE-754 style modulus).
/// @param x The dividend (numerator).
/// @param y The divisor (denominator).
/// @return The value x - trunc(x / y) * y
inline float128 fmod(const float128& x, const float128& y) {
    if (x.is_nan() || y.is_nan()) return float128::nan();
    if (y.is_zero()) return float128::nan();      // fmod(x, 0) is NaN
    if (x.is_inf()) return float128::nan();       // fmod(inf, y) is NaN
    if (x.is_zero()) return x;                    // fmod(0, y) = 0

    float128 abs_y = abs(y);
    float128 q = trunc(x / abs_y);                // Get integer quotient
    float128 r = x - q * abs_y;                   // x - trunc(x/y) * |y|

    return r;
}

/// @brief Breaks x into fractional and integer parts (like std::modf).
///
/// Decomposes the float128 value x into an integral part and a fractional part,
/// each having the same sign as x:
///   x = *iptr + return_value
///
/// Special cases:
///  - x is NaN:     *iptr = x, returns NaN
///  - x is +-Inf:    *iptr = x, returns NaN
///  - otherwise:    *iptr = trunc(x), returns x - trunc(x)
///
/// @param x    The input float128 value to split.
/// @param iptr Pointer to a float128 in which to store the integer part.
/// @return     The fractional part of x.
///
inline float128 modf(const float128& x, float128* iptr) {
    if (x.is_nan()) {
        *iptr = x;
        return x;                           // NaN
    }
    if (x.is_inf()) {
        *iptr = x;
        return float128::nan();            // fractional part = NaN
    }
    // finite case
    float128 i = trunc(x);
    *iptr = i;
    return x - i;
}

/// @brief Returns the next representable float128 after x in the direction of y.
/// @param x The starting float128 value.
/// @param y The target float128 direction.
/// @return The next representable float128 toward y.
inline float128 nextafter(const float128& x, const float128& y) {
    if (x.is_nan() || y.is_nan())
        return float128::nan();

    if (x == y)
        return y;

    if (x.is_zero()) {
        // Return the smallest subnormal with the direction of y
        return float128(y.sign(), 0, uint128(1));
    }

    bool dir_up = (x < y) ^ x.sign();

    bool sign = x.sign();
    uint16_t exp = x.exponent();
    uint128 frac = x.mantissa();

    if (x.is_normal()) {
        frac |= float128::IMPLICIT_ONE;
    }
    else {
        // subnormals act as if exponent = 1, implicit one is not added
        exp = 1;
    }

    // Move in the right direction
    if (dir_up) {
        ++frac;
        // Normalize up
        if (frac == (uint128(1) << 113)) {
            // overflow mantissa -> shift right and bump exponent
            frac >>= 1;
            ++exp;
        }
    }
    else {
        --frac;
        // Normalize down
        if (frac == uint128(0)) {
            // underflow to zero
            return float128(sign, 0, uint128(0));
        }
        if ((frac & float128::IMPLICIT_ONE) == uint128(0)) {
            // Denormal: exponent must be 0
            while ((frac & (uint128(1) << 112)) == uint128(0)) {
                frac <<= 1;
                --exp;
            }
        }
    }

    // Handle subnormal output
    if (exp <= 0) {
        return float128(sign, 0, frac >> (1 - exp));  // shift right into subnormal range
    }

    // Reconstruct normalized float128: remove implicit 1
    return float128(sign, exp, frac & float128::FRACTION_MASK);
}

/// @brief Computes the fused multiply-add of three float128 values.
/// 
/// Performs the operation a*b + c with only one final rounding,
/// maximizing precision by effectively executing the multiplication and addition
/// as a single combined operation (IEEE-754 fma semantics).
///
/// @param a The multiplicand.
/// @param b The multiplier.
/// @param c The addend.
/// @return The correctly rounded result of a*b + c as a float128.
///
/// @note Special IEEE-754 edge cases are observed:
/// - If any operand is NaN, returns NaN.
/// - If one operand is infinite and the other multiplicand is zero, returns NaN.
/// - If a*b overflows to infinity then adding c preserves the infinite result (unless c is NaN).
/// - Signed zeros and infinities follow the usual IEEE-754 sign-propagation rules.
///
/// @see std::fma(), operator*(), operator+()
inline float128 fma(const float128& a, const float128& b, const float128& c) {
    if (a.is_nan() || b.is_nan() || c.is_nan()) return float128::nan();
    if (a.is_zero() || b.is_zero()) return c;

    // Step 1: Extract significands and exponents
    uint128 mant_a = a.mantissa(); if (a.is_normal()) mant_a |= float128::IMPLICIT_ONE;
    uint128 mant_b = b.mantissa(); if (b.is_normal()) mant_b |= float128::IMPLICIT_ONE;

    int exp_ab = a.exponent() + b.exponent() - float128::EXPONENT_BIAS;
    bool sign_ab = a.sign() ^ b.sign();

    // Step 2: Full-precision multiply mantissas: 113 x 113 = 226 bits
    uint128 hi, lo;
    multiply_128x128(mant_a, mant_b, hi, lo); // gives 226 bits as hi:lo

    // Step 3: Normalize result to make it like float128 value with extended precision
    int leading = hi.clz();
    int shift = leading - (128 - 113); // shift to align top bit at position 112
    uint128 result_mant = (hi << shift) | (lo >> (128 - shift));
    exp_ab -= shift;

    // Step 4: Convert c to same scale as result_mant
    // Get c's aligned 226-bit representation
    int exp_c = c.exponent();
    uint128 mant_c = c.mantissa(); if (c.is_normal()) mant_c |= float128::IMPLICIT_ONE;
    uint128 hi_c = mant_c << 113; // shift to same position as result_mant
    int exp_diff = exp_ab - exp_c;

    // Align the smaller operand
    if (exp_diff > 0) {
        hi_c >>= exp_diff;
    }
    else if (exp_diff < 0) {
        result_mant >>= -exp_diff;
        exp_ab = exp_c;
    }

    // Step 5: Perform addition or subtraction depending on signs
    uint128 sum;
    bool result_sign;
    if (sign_ab == c.sign()) {
        sum = result_mant + hi_c;
        result_sign = sign_ab;
    }
    else {
        if (result_mant >= hi_c) {
            sum = result_mant - hi_c;
            result_sign = sign_ab;
        }
        else {
            sum = hi_c - result_mant;
            result_sign = c.sign();
        }
    }

    // Step 6: Normalize and round
    if (sum == uint128(0))
        return float128(result_sign, 0, uint128(0));
    int shift2 = sum.clz() - (128 - 113);
    sum <<= shift2;
    exp_ab -= shift2;

    uint128 final_frac = sum & float128::FRACTION_MASK;
    return float128(result_sign, exp_ab, final_frac);
}

/// @brief Reduces x mod 2pi using Payne-Hanek algorithm.
/// @param x The input float128 angle.
/// @return The reduced value r such that r = x mod 2pi, in [-pi, pi] or [0, 2pi].
/// the interim calculation is done using a 256bit float 2PI value and 1/(2PI) value
/*
float128 float128_mod_2pi(const float128& x) {
    if (x.is_nan() || x.is_inf() || x.is_zero()) return x;

    float128 x_over_2pi = float128(0.5)*( x * INV_PI_HI + x * INV_PI_LO);
	const float128 trunked = trunc(x_over_2pi);
    float128 reduced_x = x - float128(2)*(trunked * PI_HI+ trunked * PI_LO);
	float128 oneover2pi = float128(1) / (float128(2) * FLOAT128_PI);
    float128 normal=fmod(x, float128(2)*FLOAT128_PI);
    float128 diff = normal - reduced_x; 
    if (diff != float128(0.0)) {
        std::cout << "\tx=" << x << "\n";
        std::cout << "\tx/2PI=" << x / (float128(2) * FLOAT128_PI) << "\n";
        std::cout << "\t1/(2pi) high =" << float128(0.5) * INV_PI_HI << "\n";
        std::cout << "\t x over 2pi high=" << x * float128(0.5) * INV_PI_HI << "\n";
        std::cout << "\t x over 2pi low=" << x * float128(0.5) * INV_PI_LO << "\n";
        std::cout << "\t x over 2pi=" << x_over_2pi << "\n";
        std::cout << "\ttrunked =" << trunked << "\n";
        std::cout << "\treduced x=" << reduced_x << "\n";
        std::cout << "\tNormal=" << normal<< "\n";
        std::cout << "\tDifference=" << diff << "\n";
    }
    return reduced_x;
}*/

/// @brief Reduces x to the form x = k * (pi/2) + r, with r in [?pi/4, pi/4]
/// @param x Input float128 value
/// @param k Integer multiple of pi/2 (quadrant)
/// @return Remainder r = x ? k * pi/2
/// 
/*
inline float128 rem_pio2(const float128& x, int* k) {
    // Multiply x by 2/pi with full 226-bit precision
    // Store 1/(pi/2) as hi + lo (precomputed)
    static const float128 INV_PI_OVER_2_HI(false, 0x3FFF, uint128(0x28BE60DB9391054AULL, 0x7F09D5F41D000000ULL));
    static const float128 INV_PI_OVER_2_LO(false, 0x3FCC, uint128(0x0000000000000000ULL, 0x6F8F0B80B7F69A91ULL));

    // Compute exact product q = x * (2/pi)
    float128 q = x * INV_PI_OVER_2_HI;
    q += x * INV_PI_OVER_2_LO;

    // Round q to nearest integer
    float128 q_int = round(q);
    *k = int(q_int.to_int128()); // truncate to int

    // Compute reduced r = x - k * pi/2 using high+low parts
    float128 y = float128(*k);
    float128 r = x - y * HALF_PI_HI;
    r -= y * HALF_PI_LO;

    return r;
}
*/

/// @brief Compute the exponential function exp(x) using Taylor series and range reduction.
///
/// @param x The float128 input value.
/// @return The exponential e^x as a float128.
inline float128 exp(const float128& x) {
    using std::abs;

    if (x.is_nan()) return float128::nan();
    if (x.is_inf()) return x.sign() ? float128(0) : float128::infinity();
    if (x.is_zero()) return float128(1);

    bool negative = x < float128(0);
    float128 z = negative ? -x : x;
    int expo = z.exponent() - float128::EXPONENT_BIAS;

    // Range reduction: find n such that z/n is small enough for fast convergence
    int n = 1;
    if (expo > -1)
        n = expo + 2;
    z.exponent(expo - n+float128::EXPONENT_BIAS);

    float128 y = z; // / float128(n);
    float128 term = float128(1);
    float128 sum = float128(1);
    int k = 1;

    while (true) {
        term *= y;
        term /= float128(k++);
        float128 next = sum + term;
        if (next == sum) 
            break;
        sum = next;
    }

    // Raise to power n: exp(x) = (exp(x/n))^n
    //  for (int i = 1; i <= n; ++i)
    //      sum *= sum;
    // Brent enhancement avoid loss of significant digits when x is small.
    if (n > 0)
    {
        const float128 c1(1), c2(2);
        sum -= c1;
        for (int i =1; i <= n; ++i)
            sum *= (c2 + sum);
        sum += c1;
    }

    return negative ? float128(1) / sum : sum;
}

/// @brief Computes the natural logarithm of a float128 value using Newton-Raphson method.
/// Simplified and improved with the new binary storage
/// Use a taylor series until their is no more change in the result
/// Equivalent with the same standard C function call
/// ln(x) == 2( z + z^3/3 + z^5/5 ...
/// z = (x-1)/(x+1)
/// we remove the exponent before Taylor series and restore after using the identity:
/// Ln(x^y) = Ln(x) + Ln(2^y) = Ln(x) + y * ln(2) 
//
inline float128 log(const float128& x) {
	// Handle special cases
	if (x.is_nan()) return float128::nan();
	if (x.is_zero()) return float128::nan();            // log(0) is undefined
	if (x.is_inf()) return float128::infinity(false);   // log(+Inf) = +Inf
	if (x < float128(0)) return float128::nan();        // log(negative) = NaN

    float128 z = x;
    int expo = z.exponent()-float128::EXPONENT_BIAS;	// Get original exponent
    z.exponent(0+float128::EXPONENT_BIAS);			    // Set exponent to zero getting a z number beween [1..2)
	
    // Do argument reduction until argument z is below 1.1
    int no_reduction = 0;
    for (float128 limit(1.1); z>limit; ++no_reduction)
        z = sqrt(z);
    
    // number now at [1...1.1). Setup the iteration
    z = (z - float128(1)) / (z + float128(1));
    float128 zsq = z*z;
    float128 logx = z;
    // Iterate using taylor series ln(x) == 2(z + z^3/3 + z^5/5 ... )
    for (unsigned int i = 3;; i += 2)
    {
        z *= zsq;
        float128 terms = z / float128(i);
        if (logx + terms == logx)
            break;      // break when no change in the value
        logx += terms;
    }

    // Adjust result from the reduction by multiply it with 2^(k+1)
    logx *= float128(pow(2.0, (double)(no_reduction + 1)));
    if (expo != 0)  // Adjust for original exponent
    {   // Ln(x^y) = Ln(x) + Ln(2^y) = Ln(x) + y * ln(2) 
        logx += float128(expo) * FLOAT128_LN2;
    }

	return logx;
}

// @brief Computes the base-10 logarithm of a float128 value.
inline float128 log10(const float128& x) {
	// Handle special cases
	if (x.is_nan()) return float128::nan();
	if (x.is_zero()) return float128::nan(); // log10(0) is undefined
	if (x.is_inf()) return float128::infinity(false); // log10(+Inf) = +Inf
	if (x < float128(0)) return float128::nan(); // log10(negative) = NaN
	// Use change of base formula: log10(x) = log(x) / log(10)
	return log(x) / FLOAT128_LN10;
}

/// @brief Computes the base-2 logarithm of a float128 value.
inline float128 log2(const float128& x) {
	// Handle special cases
	if (x.is_nan()) return float128::nan();
	if (x.is_zero()) return float128::nan(); // log2(0) is undefined
	if (x.is_inf()) return float128::infinity(false); // log2(+Inf) = +Inf
	if (x < float128(0)) return float128::nan(); // log2(negative) = NaN
	// Use change of base formula: log2(x) = log(x) / log(2)
	return log(x) / FLOAT128_LN2;
}

/// @brief Computes x^y for float128 values.
/// Implements pow(x, y) = exp(y * log(x)), with special handling for edge cases.
inline float128 pow(const float128& base, const float128& exponent) {
    // Handle NaN cases
    if (base.is_nan() || exponent.is_nan()) return float128::nan();

    // Handle 0^0 (conventionally 1)
    if (base.is_zero() && exponent.is_zero()) return float128(1);

    // 0^y, y > 0 = 0
    if (base.is_zero() && exponent > float128(0)) return float128(0);

    // 0^y, y < 0 = +inf
    if (base.is_zero() && exponent < float128(0)) return float128::infinity(false);

    // 1^y = 1
    if (base == float128(1)) return float128(1);

    // x^0 = 1
    if (exponent.is_zero()) return float128(1);

    // x^1 = x
    if (exponent == float128(1)) return base;

    // -1^+-inf = 1
    if (base == float128(-1) && exponent.is_inf())
        return float128(1);

    if (exponent.is_inf()) {
        if (abs(base) > float128(1)) {
            return exponent.sign() ? float128(0) : float128::infinity();
        }
        else if (abs(base) < float128(1)) {
            return exponent.sign() ? float128::infinity() : float128(0);
        }
        else {
            return float128(1); // |base| == 1
        }
    }

    // Handle negative base
    if (base < float128(0)) {
        // Check if exponent is integer
        float128 trunc_exp = trunc(exponent);
        if (trunc_exp != exponent)
            return float128::nan();  // log(negative) undefined for non-integer exponent

        // Define helper lambda for checking odd integers
        // Lambda to check for odd integer
        auto is_odd_integer = [](const float128& x) {
            int128 ix = int128(trunc(x));
            return bool(ix % int128(2) != int128(0));
            };

        // Use pow(abs(base), y) and negate if y is odd integer
        float128 abs_base = -base;
        float128 result = exp(exponent * log(abs_base));
        return is_odd_integer(exponent) ? -result : result;
    }

    // General case: pow(x, y) = exp(y * log(x))
    return exp(exponent * log(base));
}


// Trigonometric functions

/// @brief Computes the sine of a float128 value.
/// Use the taylor series.Sin(x) = x - x ^ 3 / 3!+ x ^ 5 / 5!...
///   1) However first reduce x to between 0..2*PI 
///   2) Then reduced further to between 0..PI using sin(x+PI)=-Sin(x) or an extra reduction of argument
///   3) Finally reduced it to a small number using 8*ceil(log(2)*log(precision)) as reduction factor,
///		using the trisection identity: sin(3x)=3*sin(x)-4*sin(x)^3
///   4) Then Do the taylor using a coefficient scaling of 5 Taylor terms at a time
///	  5) Then reverse the reduction factor
///   The argument reduction is used to reduced the number of Taylor iterations 
///   and to minimize round off erros and calculation time
///   sin(0)==0
inline float128 sin(const float128& x) {
	// Handle special cases
	if (x.is_nan()) return float128::nan();
	if (x.is_zero()) return float128(0);
	if (x.is_inf()) return float128::nan(); // sin(Inf) is undefined

	// Reduce x to the range [-pi, pi] using mod 2pi
    float128 reduced_x = x;
    const float128 twopi(float128(2)*FLOAT128_PI);
    if (abs(x) > twopi)
        reduced_x = fmod(x, twopi); //*/ reduced_x = float128_mod_2pi(x);
    if (reduced_x < float128(0)) reduced_x += twopi;
    // reduced it to [0..2pi]
	bool flip_sign = false;
    if (reduced_x < float128(0))
    {
        reduced_x = -reduced_x;  // sin(-x) = -sin(x), so flip sign later
        flip_sign = true;
    }
    // redcued it to [0..pi]
    if (reduced_x > FLOAT128_PI)
    {
        reduced_x -= FLOAT128_PI;
        flip_sign = !flip_sign;
    }
    // reduced it from [0..pi] -> [0..pi/2]
    const float128 half(0.5);

    if (reduced_x > FLOAT128_PI*half)
        reduced_x = FLOAT128_PI - reduced_x;
    
    const float128 c3(3);
    const float128 c4(4);

    // Now use the trisection identity sin(3x)=3*sin(x)-4*sin(x)^3
	// until argument is less than 0.1 for faster Taylor series convergence
	// k is the number of times we reduced the argument. The redcued_x is now in the range of [0..pi/2];
    // using double for the log is fine here. k = ceil(log(ratio)/ log(3.0));
	// max k will max be 3. meaning we will perform zero, one, two or three reductions
    const double ratio = double(reduced_x) / 0.1;
    const int k = (ratio > 1) ? int(ceil(log(ratio) / log(3.0))) : 0;
    if( k>0 )
        reduced_x /= float128(pow(3, k));

	// Use Taylor series expansion for small x
	float128 term = reduced_x;  // First term: x^1 / 1!
	float128 result = term;
	const float128 x_squared = reduced_x * reduced_x;
	for (int n = 3; ; n+=2) { // Typically loop 8 to 10 times before float128 termination criteria is satisfied
		term = -term * x_squared / float128(n * (n -1)); // (-1)^(n/2)*x^n / n!
        if (result == result + term) {
           break;
        }  
        result += term;    
	}

    // Reverse argument reductions
    for (int i=k; i > 0; --i)
        result *= (c3 - c4 * result*result);
    if(flip_sign)
		result = -result;  // sin(-x) = -sin(x)
	return result;
}

/// @brief Computes the cosine of a float128 value.
/// Use the cos(x)=sqrt(1+sin(x)^2)
///	This is faster than a Taylor series of cos(x) since sin(x) usually is faster and more accurate thatn the corresponding Taylor series of cos(x)
float128 cos(const float128& x) {
	// Handle special cases
	if (x.is_nan()) return float128::nan();
	if (x.is_zero()) return float128(1);
	if (x.is_inf()) return float128::nan(); // cos(Inf) is undefined

    // Reduce x to the range [0, 2pi] using mod 2pi
    float128 reduced_x = x;
    const float128 twopi(float128(2) * FLOAT128_PI);
    if (abs(x) > twopi)
        reduced_x = fmod(x, twopi); // reduced_x = float128_mod_2pi(x);
    if (reduced_x < float128(0)) reduced_x += twopi;
    const float128 sinx(sin(reduced_x));
    // after reducing x into [0,2pi)
    // How many half-pi's fit into reduced_x?
    const float128 half_pi = FLOAT128_PI * float128(0.5);
    float128 qf = reduced_x / half_pi;    // in [0,4)
    const int      quad = int(trunc(qf)); // 0,1,2,3
    // quad == 0 -> x_rd  [0,pi/2)
    // quad == 1 -> x_rd  [pi/2,pi)
    // quad == 2 -> x_rd  [pi,3pi/2)
    // quad == 3 -> x_rd  [3pi/2,2pi)
    const float128 c1(1);
    float128 cosx = c1 - sinx * sinx; // rounding can this make cosx dip to a small negative number
    if (cosx < float128(0)) cosx = float128(0); 
    cosx = sqrt(cosx);
    if(quad==1||quad == 2)
       cosx = -cosx;
    return cosx;
}

/// @brief Computes the tangent of a float128 value.
///   Use the identity tan(x)=Sin(x)/Sqrt(1-Sin(x)^2)
///   However first reduce x to between 0..2PI so we can check for domain error
///	 tan(0)==0
///  
float128 tan(const float128& x) {
	// Handle special cases
	if (x.is_nan()) return float128::nan();
	if (x.is_zero()) return float128(0);
	if (x.is_inf()) return float128::nan(); // tan(Inf) is undefined

    // Reduce x to the range [0, 2pi] using mod 2pi
    float128 reduced_x = x;
    const float128 twopi(float128(2) * FLOAT128_PI);
    if (abs(x) > twopi)
        reduced_x = fmod(x, twopi); // reduced_x = float128_mod_2pi(x);
    if (reduced_x < float128(0)) reduced_x += twopi;

    const float128 half_pi(FLOAT128_PI * float128(0.5));
    if (reduced_x==half_pi || reduced_x == FLOAT128_PI * float128(1.5))
    {
        errno = ERANGE;
        return reduced_x!=half_pi ? -float128::infinity() : float128::infinity();
    }
    float128 qf = reduced_x / half_pi;    // in [0,4)
    const int      quad = int(trunc(qf)); // 0,1,2,3
    // quad == 0 -> x_rd  [0,pi/2)
    // quad == 1 -> x_rd  [pi/2,pi)
    // quad == 2 -> x_rd  [pi,3pi/2)
    // quad == 3 -> x_rd  [3pi/2,2pi)
    float128 tanx = sin(reduced_x);
    const float128 c1(1);
    if (quad==0 || quad == 3)
        tanx /= sqrt(c1-tanx*tanx);
    else
        tanx /= -sqrt(c1 - tanx * tanx);
	return tanx;
}

/// @brief Computes the arcsine of a float128 value.
///   Use a Taylor series until their is no more change in the result
///   asin(x) == x + x^3/(2*3)+(1*3)x^5/(2*4*5)+(1*3*5)x^7/(2*4*6*7)....
///   Use argument reduction via the identity arcsin(x)=2arcsin(x)/(sqrt(2)*sqrt(1+sqrt(1-x*x)))
///	  Note: asin(0)==0, asin(1)==PI/2, asin(-1)==-PI/2
float128 asin(const float128& x) {
    // Handle special cases
    if (x.is_nan()) return float128::nan();
    if (x.is_zero()) return float128(0);
    if (x.is_inf() || abs(x) > float128(1)) {
        errno = EDOM; // Domain error for asin outside [-1, 1]
        return float128::nan();
    }
    // More shortcuts
    const float128 c1(1);
    if( abs(x) == c1 ) {
        return x > float128(0) ? FLOAT128_PI * float128(0.5) : -FLOAT128_PI * float128(0.5);
	}
    const bool negative = x.sign();
    float128 reduced_x(abs(x));
	// Now the argument is in the range (0..1)
    // Use argument reduction: asin(x) = 2 * asin(x / sqrt(2)*sqrt(c1 + sqrt(1 - x^2)))
	// until argument is less than 0.1 for faster convergence
    // in worst case we would need a maximum of 4 reduction to get the number < 0.1
    const float128 sqrt2 = sqrt(float128(2));
    int k=0;
    for(; reduced_x>float128(0.1);++k)
        reduced_x /= sqrt2*sqrt(c1 + sqrt(c1-reduced_x*reduced_x));

    // Use Taylor series expansion for small x
    float128 term = reduced_x;  // First term: x/1
    float128 result = term;
    for (int n = 3; ; n += 2) { // Typically loop 8 to 10 times before float128 termination criteria is satisfied
        const float128 uconst((n - 2) * (n - 2));
        const float128 lconst(n * (n - 1));
        term *= uconst * reduced_x * reduced_x / lconst; 
        if (result == result + term) {
            break;      // break when no change in the value
        }
        result += term;
    }
    // Reverse argument reduction
    result *= float128(pow(2, k));
    if(negative)  // handle sign if the original x < 0
		result = -result;  // asin(-x) = -asin(x)
    return result;
}

/// @brief Computes the arccosine of a float128 value.
///  Use the identity Arccos(x)=PI/2 - Arcsin(x) or ArcCos(x)=0.5*PI-ArcSin(x)
///  Shortcut arccos(-1)==PI and arccos(1)==0 and arccos(0)=PI/2
///
float128 acos(const float128& x) {
    // Handle special cases
    if (x.is_nan()) return float128::nan();
    if (x.is_zero()) return FLOAT128_PI * float128(0.5);
    if (x.is_inf() || abs(x) > float128(1)) {
        errno = EDOM; // Domain error for acos outside [-1, 1]
        return float128::nan();
    }
    // More shortcuts
    const float128 c1(1);
    if( abs(x) == c1 ) 
        return x > float128(0) ? float128(0) : FLOAT128_PI;
    return FLOAT128_PI * float128(0.5) - asin(x);
}

/// @brief Computes the arctangent of a float128 value.
/// Use the identity atan(x) = asin(x / sqrt(1 + x^2))
float128 atan(const float128& x) {
	// Handle special cases
	if (x.is_nan()) return float128::nan();
	if (x.is_zero()) return float128(0);
	if (x.is_inf()) return x > float128(0) ? float128::infinity(false) : float128::infinity(true); // atan(+Inf) = pi/2, atan(-Inf) = -pi/2
	
	// Use the identity atan(x) = asin(x / sqrt(1 + x^2))
    float128 result = asin(x / sqrt(float128(1) + x * x));
    
	return result;
}
 
/// @brief Computes the arctangent of a float128 value with two arguments (atan2).
float128 atan2(const float128& y, const float128& x) {
	// Handle special cases
	if (y.is_nan() || x.is_nan()) return float128::nan();
	if (x.is_zero() && y.is_zero()) return float128::nan(); // atan2(0, 0) is undefined
	if (x.is_zero()) return y > float128(0) ? float128::infinity(false) : float128::infinity(true); // atan2(y, 0) = pi/2 or -pi/2
	
    // Use atan(y/x) and adjust based on quadrant
	float128 angle = atan(y / x);
	if (x < float128(0)) {
		angle += (y >= float128(0)) ? float128(FLOAT128_PI) : float128(-FLOAT128_PI);
	}
	return angle;
}


/// Hyperbolic functions

/// @brief Computes the sinh of a float128 value.
///   Use a taylor series until their is no more change in the result
///   sinh(x) == x + x^3/3!+x^5/5!+....
///   Use argument reduction via sinh(3x)=sinh(x)(3+4sinh^2(x))
/// sinh(0)==0
inline float128 sinh(const float128& x) {
    // Handle special cases
    if (x.is_nan()) return float128::nan();
    if (x.is_zero()) return float128(0);
    if (x.is_inf()) return float128::nan(); // sin(Inf) is undefined

    // Large magnitude of x
    if (abs(x) <= float128(8)) {
        // Large-x: use exp(x) definition
        //       sinh(x) = 0.5(e^x - e^(-x))
        //       handles x >> 1 efficiently
		const float128 exp_x = exp(x);
        return (exp_x - float128(1) / exp_x) * float128(0.5);
    }

    // Reduce x to the range > 0
    float128 reduced_x = x;
    bool flip_sign = false;
    if (reduced_x < float128(0))
    {
        reduced_x = -reduced_x;  // sinh(-x) = -sinh(x), so flip sign later
        flip_sign = true;
    }

    const float128 c3(3);
    const float128 c4(4);

    // Now use the trisection identity sinh(3x)=3*sinh(x)+4*sinh(x)^3
    // until argument is less than 0.1 for faster Taylor series convergence
    // k is the number of times we reduced the argument. 
    // using double for the log is fine here. k = ceil(log(ratio)/ log(3.0));
    const double ratio = double(reduced_x) / 0.1;
    const int k = (ratio > 1) ? int(ceil(log(ratio) / log(3.0))) : 0;
    if (k > 0)
        reduced_x /= float128(pow(3, k));

    // Use Taylor series expansion for small x
    float128 term = reduced_x;  // First term: x^1 / 1!
    float128 result = term;
    const float128 x_squared = reduced_x * reduced_x;
    for (int n = 3; ; n += 2) { // Typically loop 8 to 10 times before float128 termination criteria is satisfied
        term *= x_squared / float128(n * (n - 1)); // (n/2)*x^n / n!
        if (result == result + term) {
            break;
        }
        result += term;
    }

    // Reverse argument reductions
    for (int i = k; i > 0; --i)
        result *= (c3 + c4 * result * result);
    if (flip_sign)
        result = -result;  // sinh(-x) = -sinh(x)
    return result;
}

/// @brief Computes the cosh of a float128 value.
///   Use a taylor series until their is no more change in the result
///   cosh(x) == 1 + x^2/2!+x^4/4!+....
///   Use argument reduction via cosh(3x)=cosh(x)(4cosh^2(x)-3)	
///	 cosh(0)==1
inline float128 cosh(const float128& x) {
    // Handle special cases
    if (x.is_nan()) return float128::nan();
    if (x.is_zero()) return float128(1);
    if (x.is_inf()) return float128::nan(); // sin(Inf) is undefined

    // Large magnitude of x
    if (abs(x) <= float128(8)) {
        // Large-x: use exp(x) definition
        //       cosh(x) = 0.5(e^x + e^(-x))
        //       handles x >> 1 efficiently
		const float128 exp_x = exp(x);
        return (exp_x + float128(1) / exp_x) * float128(0.5);
    }

    // Reduce x to the range to > 0
    float128 reduced_x = x;
    if (reduced_x < float128(0))
    {
        reduced_x = -reduced_x;  // cosh(-x) = +cosh(x)
    }

    const float128 c3(3);
    const float128 c4(4);

    // Now use the trisection identity cosh(3x)=cosh(x)(4Cosh^2(x)-3)
    // until argument is less than 0.1 for faster Taylor series convergence
    // k is the number of times we reduced the argument. 
    // using double for the log is fine here. k = ceil(log(ratio)/ log(3.0));
    const double ratio = double(reduced_x) / 0.1;
    const int k = (ratio > 1) ? int(ceil(log(ratio) / log(3.0))) : 0;
    if (k > 0)
        reduced_x /= float128(pow(3, k));

    // Use Taylor series expansion for small x
    float128 term = float128(1);  // First term: x^0 / 0!
    float128 result = term;
    const float128 x_squared = reduced_x * reduced_x;
    for (int n = 2; ; n += 2) { // Typically loop 8 to 10 times before float128 termination criteria is satisfied
        term *= x_squared / float128(n * (n - 1)); // (n/2)*x^n / n!
        if (result == result + term) {
            break;
        }
        result += term;
    }

    // Reverse argument reductions
    for (int i = k; i > 0; --i)
        result *= (c4 * result * result-c3);

    return result;
}

/// @brief Computes the tanh of a float128 value.
/// Description:
///	tanh = (exp(x)-exp(-x))/(exp(x)+exp(-x))=(e^(2x)-1/(e^(2x)+1)
///	tanh(0)==0
/// 
inline float128 tanh(const float128& x) {
    // Handle special cases
    if (x.is_nan()) return float128::nan();
    if (x.is_zero()) return float128(0);
    if (x.is_inf()) return x > float128(0) ? float128(1) : float128(-1); // tanh(+Inf) = 1, tanh(-Inf) = -1

    float128 result = exp(x);
	const float128 c1(1);
    result *= result; // square it
    result = (result - c1) / (result + c1);
    return result;
}


/// @brief Inverse hyperbolic sine: asinh(x) = ln( x + sqrt(x^2 + 1) )
static inline float128 asinh(const float128& x) {
    using std::abs;
    if (x.is_nan())  return float128::nan();
    if (x.is_inf())  return x;            // asinh(+-infinity)=+-infinity
    if (x.is_zero()) return float128(0);

    float128 ax = abs(x);

    // For very small |x|, sinh^-1(x) ~ x + x^3/6 + ...; avoid cancelation:
    const float128 ASINH_TAYLOR_LIMIT = float128(ldexp(1.0, -8));
    if (ax < ASINH_TAYLOR_LIMIT) {
        // Taylor: x + x^3/6 + x^5/40 + ...
        float128 term = x, sum = x;
        float128 x2 = x * x;
        for (int n = 1; ; ++n) {
            // term_{n+1} = term_n * x^2 * (2n?1)/(2n+1)
            term = term * x2 * float128((2 * n - 1)) / float128((2 * n + 1));
            if (sum == sum + term) break;
            sum += term;
        }
        return sum;
    }

    // General: ln( x + sqrt(x^2 + 1) )
    float128 inside = sqrt(x * x + float128(1));
    float128 sum = x + inside;
    return log(sum);
}

/// @brief Inverse hyperbolic cosine: acosh(x) = ln( x + sqrt(x^2 - 1) )
static inline float128 acosh(const float128& x) {
    using std::sqrt;

    // Handle special cases:
    if (x.is_nan())   return float128::nan();
    if (x < float128(1)) {
        // acosh undefined for x<1
        errno = ERANGE;
        return float128::nan();
    }
    if (x.is_inf())   return float128::infinity(false); // acosh(+infinity)=+infinity
    if (x == float128(1)) return float128(0);           // acosh(1)=0

    // Compute sqrt(x^2 - 1) in a stable way:
    // For very large x, sqrt(x^2 - 1) ~ x - 1/(2x), so x+sqrt~2x
    float128 x2m1 = x * x - float128(1);
    float128 root = sqrt(x2m1);

    // acosh(x) = ln( x + sqrt(x^2 - 1) )
    return log(x + root);
}


/// @brief Inverse hyperbolic tangent: atanh(x) = 0.5 * ln((1 + x)/(1 ? x))
static inline float128 atanh(const float128& x) {
    using std::abs;
    if (x.is_nan())  return float128::nan();
    if (abs(x) >= float128(1)) {
        // atanh(+-1) = +-infinity; |x|>1 -> NaN
        errno = ERANGE;
        return (x == float128(1)) ? float128::infinity(false)
            : (x == float128(-1)) ? -float128::infinity()
            : float128::nan();
    }
    if (x.is_zero()) return float128(0);

    // For tiny x, atanh(x) ~ x + x^3/3 + ...
    const float128 ATANH_TAYLOR_LIMIT = float128(ldexp(1.0, -8));
    float128 ax = abs(x);
    if (ax < ATANH_TAYLOR_LIMIT) {
        float128 term = x, sum = x;
        float128 x2 = x * x;
        for (int n = 1; ; ++n) {
            // term_{n+1} = term_n * x^2 * n/(n+0.5)
            term = term * x2 * float128(n) / float128(2 * n + 1);
            if (sum == sum + term) break;
            sum += term;
        }
        return sum;
    }

    // General: 0.5 * ln((1+x)/(1?x))
    float128 num = float128(1) + x;
    float128 den = float128(1) - x;
    return float128(0.5) * log(num / den);
}


#include <cmath>    // for FP_NAN, FP_INFINITE, etc.

//-----------------------------------------------------------------------------
// c style FP classification & signbit for float128
//-----------------------------------------------------------------------------

/// @brief Classification of float128 in the style of std::fpclassify().
/// @param x The float128 to classify.
/// @return One of FP_ZERO, FP_SUBNORMAL, FP_NORMAL, FP_INFINITE, or FP_NAN.
inline int fpclassify(const float128& x) {
    if (x.is_nan())       return FP_NAN;
    if (x.is_inf())       return FP_INFINITE;
    if (x.is_zero())      return FP_ZERO;
    if (x.is_subnormal()) return FP_SUBNORMAL;
    return FP_NORMAL;
}

/// @brief Test the sign bit of a float128, like std::signbit().
/// @param x The float128 to test.
/// @return true if x is negative (including -0), false otherwise.
inline bool signbit(const float128& x) {
    return x.sign();
}


#include <limits>

//-----------------------------------------------------------------------------
// std::numeric_limits<float128> specialization
//-----------------------------------------------------------------------------

namespace std {
    template<>
    class numeric_limits<float128> {
    public:
        static constexpr bool is_specialized = true;

        // --- range ------------------------------------------------------------
        static float128 min()      noexcept { return FLOAT128_MIN; }
        static float128 lowest()   noexcept { return -FLOAT128_MAX; }
        static float128 max()      noexcept { return FLOAT128_MAX; }

        // --- precision --------------------------------------------------------
        static constexpr int digits = 113;  // bits of precision
        static constexpr int digits10 = 34;   // floor(digits*log10(2))
        static constexpr int max_digits10 = 35;   // ceil(1+digits*log10(2))
        static constexpr int radix = 2;    // binary

        // --- epsilon & rounding ------------------------------------------------
        static float128 epsilon()    noexcept { return FLOAT128_EPSILON; }
        static float128 round_error() noexcept { return float128(0.5); }

        // --- denormals ---------------------------------------------------------
        static float128 denorm_min()  noexcept {
            // smallest positive subnormal: sign=0, exp=0, frac=1
            return float128(false, 0, uint128(1));
        }
        static constexpr float_denorm_style has_denorm = denorm_present;
        static constexpr bool             has_denorm_loss = false;

        // --- infinities and NaNs ----------------------------------------------
        static constexpr bool has_infinity = true;
        static constexpr bool has_quiet_NaN = true;
        static constexpr bool has_signaling_NaN = true;
        static constexpr float_round_style round_style = round_to_nearest;

        // --- signedness --------------------------------------------------------
        static constexpr bool is_signed = true;
        static constexpr bool is_integer = false;
        static constexpr bool is_exact = false;

        // --- IEEE-754 flags ----------------------------------------------------
        static constexpr bool is_iec559 = true;
        static constexpr bool traps = false;
        static constexpr bool tinyness_before = false;
    };
} // namespace std


#endif
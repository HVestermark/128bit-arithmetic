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
 * 01.03    HVE/19-Nov-2026 +, -, *, / and sqrt are correctly rounded (round to nearest, ties to even) with
 *                          overflow to +-inf, underflow to subnormals or zero, and subnormal operands.
 *                          New private helpers unpack() and round_pack(). / uses a restoring division and
 *                          sqrt an integer square root instead of Newton iterations. fma() rounds once.
 *                          denorm_min * x and denorm_min / x no longer loop forever.
 *                          Signed zeros: x - x = +0, 0/x and x/inf have the sign of the quotient,
 *                          float128(-0.0) keeps the sign. sqrt(-inf) is NaN.
 *                          NaN > x and NaN >= x are false.
 *                          round() no longer uses trunc(x + 0.5) (wrong for 0.5 - 2^-114 with rounding),
 *                          fmod(x, y) returns x when |x| < |y|.
 *                          Portability: no extra qualification of members, no unsigned int(...) cast,
 *                          <cmath> included, cos, tan, asin, acos, atan, atan2 inline.
 * 01.04    HVE/19-Nov-2026 Exact conversions. float128(uint128/int128) rounds to nearest above 2^113.
 *                          float128(double) handles subnormal doubles. Conversion to double and float
 *                          rounds to nearest (with subnormal results); to char..long long goes through
 *                          int128 instead of double (values outside the type are taken modulo 2^N,
 *                          as for the unsigned types).
 *                          float128(string) and operator>> convert exactly (big-integer arithmetic,
 *                          correctly rounded, subnormals); "0" no longer recurses; an exponent too large
 *                          gives +-inf or +-0 instead of an exception.
 *                          toString() gives the correctly rounded 34 significant digits.
 *                          FLOAT128_LN2 and FLOAT128_LN10 correctly rounded (were 1 and 2 ulp low).
 *                          nan() is a quiet NaN (top fraction bit). numeric_limits<float128>: digits10 33,
 *                          max_digits10 36, infinity(), quiet_NaN(), signaling_NaN(), min_exponent,
 *                          max_exponent, min_exponent10, max_exponent10, is_bounded, is_modulo.
 *                          ldexp and frexp handle subnormal arguments and results; fmod is exact;
 *                          modf(+-inf) returns +-0, and a zero fractional part has the sign of x;
 *                          nextafter steps by one encoding.
 * 01.05    HVE/19-Nov-2026 exp, log, log10, log2, pow, sinh, cosh, tanh, asinh, acosh and atanh rewritten on a
 *                          double-float128 core (hi + lo, about 226 bits, exact two_sum/two_prod via fma) with
 *                          one rounding at the end: within 0.5 ulp plus a few 2^-100 ulp, subnormal results
 *                          rounded once, accurate near 1 and for small arguments (no cancellation).
 *                          Special values per C99 Annex F: log(+-0) = -inf, pow(NaN, 0) = pow(1, NaN) = 1,
 *                          pow(-0, -odd) = -inf, sinh/cosh(+-inf), overflow to +-inf, tanh(large) = +-1.
 *                          asinh, acosh and atanh are no longer static.
 *                          sin, cos and tan: Payne-Hanek reduction with a 17152-bit 2/pi table (exact for
 *                          every |x|) and Taylor series in double-float128; asin, acos, atan and atan2: one
 *                          Newton correction of the double atan, cancellation-free forms near +-1; atan(+-inf)
 *                          and atan2 special cases per C99 Annex F.
 *
 * End of Change Record
 * --------------------------------------------------------------------------
*/

/* define version string */
[[maybe_unused]] static char _VFLOAT128_[] = "@(#)float128.h 01.05 -- Copyright (C) Henrik Vestermark";

#pragma once
#include "uint128.h"  // float128 run on top of the uint128 existing class
#include "int128.h"

#include <algorithm>
#include <cmath>
#include <string>
#include <utility>
#include <cstddef>
#include <vector>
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

/// @brief Minimal unsigned big integer for the exact decimal conversions (float128(string) and toString()).
namespace float128_detail {
    struct BigUInt {
        std::vector<uint32_t> w;                        // little-endian 32-bit words, no leading zero words

        BigUInt() {}
        explicit BigUInt(const uint128& v) {
            const uint64_t lo = v.low(), hi = v.high();
            w = { uint32_t(lo), uint32_t(lo >> 32), uint32_t(hi), uint32_t(hi >> 32) };
            trim();
        }
        void trim() { while (!w.empty() && w.back() == 0) w.pop_back(); }
        bool is_zero() const { return w.empty(); }
        /// @brief *this = *this * m + a
        void mul_add(uint32_t m, uint32_t a) {
            uint64_t carry = a;
            for (uint32_t& x : w) { const uint64_t t = uint64_t(x) * m + carry; x = uint32_t(t); carry = t >> 32; }
            if (carry != 0) w.push_back(uint32_t(carry));
        }
        void mul_pow10(long n) {
            static const uint32_t p10[9] = { 1u, 10u, 100u, 1000u, 10000u, 100000u, 1000000u, 10000000u, 100000000u };
            for (; n >= 9; n -= 9) mul_add(1000000000u, 0);
            if (n > 0) mul_add(p10[n], 0);
        }
        void mul_pow5(long n) {
            uint32_t p = 1;
            for (; n >= 13; n -= 13) mul_add(1220703125u, 0);   // 5^13
            for (; n > 0; --n) p *= 5;
            if (p != 1) mul_add(p, 0);
        }
        /// @brief *this /= d, returns the remainder
        uint32_t div_small(uint32_t d) {
            uint64_t r = 0;
            for (size_t i = w.size(); i-- > 0;) { const uint64_t t = (r << 32) | w[i]; w[i] = uint32_t(t / d); r = t % d; }
            trim();
            return uint32_t(r);
        }
        int bit_length() const {
            if (w.empty()) return 0;
            int n = 32 * int(w.size() - 1);
            for (uint32_t t = w.back(); t != 0; t >>= 1) ++n;
            return n;
        }
        void shl(int n) {
            if (w.empty() || n <= 0) return;
            const int words = n / 32, b = n % 32;
            w.insert(w.begin(), size_t(words), 0u);
            if (b != 0) {
                uint32_t carry = 0;
                for (size_t i = size_t(words); i < w.size(); ++i) { const uint32_t t = w[i]; w[i] = (t << b) | carry; carry = t >> (32 - b); }
                if (carry != 0) w.push_back(carry);
            }
        }
        void shr1() {
            for (size_t i = 0; i < w.size(); ++i) w[i] = (w[i] >> 1) | (i + 1 < w.size() ? (w[i + 1] << 31) : 0u);
            trim();
        }
        static int cmp(const BigUInt& a, const BigUInt& b) {
            if (a.w.size() != b.w.size()) return a.w.size() < b.w.size() ? -1 : 1;
            for (size_t i = a.w.size(); i-- > 0;)
                if (a.w[i] != b.w[i]) return a.w[i] < b.w[i] ? -1 : 1;
            return 0;
        }
        /// @brief *this -= b (requires *this >= b)
        void sub(const BigUInt& b) {
            uint64_t borrow = 0;
            for (size_t i = 0; i < w.size(); ++i) {
                const uint64_t bi = (i < b.w.size() ? b.w[i] : 0u) + borrow;
                borrow = uint64_t(w[i]) < bi ? 1 : 0;
                w[i] = uint32_t(uint64_t(w[i]) - bi);
            }
            trim();
        }
        /// @brief Bits [pos, pos + 32) (pos >= 0)
        uint32_t get32(int pos) const {
            const size_t k = size_t(pos) / 32;
            const uint64_t lo = k < w.size() ? w[k] : 0u, hi = k + 1 < w.size() ? w[k + 1] : 0u;
            return uint32_t(((hi << 32) | lo) >> (pos % 32));
        }
        /// @brief Bits [pos, pos + 128) as a uint128 (pos >= 0)
        uint128 bits128(int pos) const {
            return uint128((uint64_t(get32(pos + 96)) << 32) | get32(pos + 64), (uint64_t(get32(pos + 32)) << 32) | get32(pos));
        }
        /// @brief True if any bit below pos is set
        bool any_below(int pos) const {
            const size_t k = size_t(pos) / 32;
            for (size_t i = 0; i < k && i < w.size(); ++i) if (w[i] != 0) return true;
            return k < w.size() && pos % 32 != 0 && (w[k] << (32 - pos % 32)) != 0;
        }
        /// @brief *this >>= n
        void shr(int n) {
            if (n <= 0 || w.empty()) return;
            const size_t words = size_t(n / 32);
            const int b = n % 32;
            if (words >= w.size()) { w.clear(); return; }
            w.erase(w.begin(), w.begin() + std::ptrdiff_t(words));
            if (b != 0)
                for (size_t i = 0; i < w.size(); ++i) w[i] = (w[i] >> b) | (i + 1 < w.size() ? (w[i + 1] << (32 - b)) : 0u);
            trim();
        }
        /// @brief Keep the low n bits
        void keep_low(int n) {
            const size_t words = size_t((n + 31) / 32);
            if (w.size() > words) w.resize(words);
            if (n % 32 != 0 && w.size() == words) w.back() &= (1u << (n % 32)) - 1u;
            trim();
        }
        /// @brief *this * m
        BigUInt mul128(const uint128& m) const {
            const uint32_t mw[4] = { uint32_t(m.low()), uint32_t(m.low() >> 32), uint32_t(m.high()), uint32_t(m.high() >> 32) };
            BigUInt r;
            r.w.assign(w.size() + 4, 0u);
            for (size_t i = 0; i < w.size(); ++i) {
                uint64_t carry = 0;
                for (size_t j = 0; j < 4; ++j) {
                    const uint64_t t = uint64_t(w[i]) * mw[j] + r.w[i + j] + carry;
                    r.w[i + j] = uint32_t(t);
                    carry = t >> 32;
                }
                r.w[i + 4] = uint32_t(carry);
            }
            r.trim();
            return r;
        }
        /// @brief Decimal digits (no leading zeros; "0" for zero)
        std::string to_decimal() const {
            if (w.empty()) return "0";
            BigUInt t = *this;
            std::vector<uint32_t> groups;                // base 10^9, least significant first
            while (!t.is_zero()) groups.push_back(t.div_small(1000000000u));
            std::string out = std::to_string(groups.back());
            for (size_t i = groups.size() - 1; i-- > 0;) {
                const std::string g = std::to_string(groups[i]);
                out.append(9 - g.size(), '0');
                out += g;
            }
            return out;
        }
    };
} // namespace float128_detail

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

    /// @brief round(sig / 2^shift) to nearest, ties to even (sig < 2^113, shift >= 1).
    static uint128 round_shift(const uint128& sig, int shift) {
        if (shift > 113) return uint128(0);
        const uint128 q = sig >> shift, rem = sig - (q << shift), half = uint128(1) << (shift - 1);
        return (rem > half || (rem == half && q.is_odd())) ? q + uint128(1) : q;
    }

    /// @brief Encoding without the sign of |*this| (finite, nonzero) rounded to nearest in a binary format with
    ///        p significand bits and exponent range [emin, emax] (bias emax): double 53/-1022/1023, float 24/-126/127.
    /// @details Subnormal results and overflow to inf (all-ones exponent field) included.
    uint64_t to_narrow(int p, int emin, int emax) const {
        int32_t e;
        uint128 sig;
        unpack(e, sig);
        const int32_t E = e - EXPONENT_BIAS;            // |x| = sig / 2^112 * 2^E
        if (E > emax) return uint64_t(2 * emax + 1) << (p - 1);
        int shift = 113 - p;
        if (E < emin) shift += int(std::min<int32_t>(emin - E, 200));
        const uint64_t m = round_shift(sig, shift).low();
        if (E < emin) return m;                         // subnormal (m == 2^(p-1) is the smallest normal)
        return (uint64_t(E + emax - 1) << (p - 1)) + m; // a carry out of m moves into the exponent field
    }

    /// @brief Converts the float128 value to a double, rounded to nearest (ties to even).
    double to_double() const {
        uint64_t r;
        if (is_nan()) r = 0x7FF8000000000000ull;
        else if (is_inf()) r = 0x7FF0000000000000ull;
        else if (is_zero()) r = 0;
        else r = to_narrow(53, -1022, 1023);
        if (sign()) r |= uint64_t(1) << 63;
        double result;
        std::memcpy(&result, &r, sizeof(double));
        return result;
    }

    /// @brief Converts the float128 value to a float, rounded to nearest (ties to even), with one rounding.
    float to_float() const {
        uint32_t r;
        if (is_nan()) r = 0x7FC00000u;
        else if (is_inf()) r = 0x7F800000u;
        else if (is_zero()) r = 0;
        else r = uint32_t(to_narrow(24, -126, 127));
        if (sign()) r |= uint32_t(1) << 31;
        float result;
        std::memcpy(&result, &r, sizeof(float));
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
    ///  � Truncates toward zero.  
    ///  � NaN/+-Inf -> 0.  
    ///  � Positive overflow clamps to INT128_MAX.  
    ///  � Negative overflow clamps to INT128_MIN (exact ?2^127 maps to INT128_MIN).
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
                // Only exactly -2^127 is representable: that�s 1.0 * 2^127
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

    // --------------------------------------------------------------------
    // Helpers for correctly rounded arithmetic
    // --------------------------------------------------------------------

    /// @brief Unpack a finite, nonzero value into a 113-bit significand with bit 112 set and a biased exponent.
    /// @details value = sig * 2^(e - EXPONENT_BIAS - 112). A subnormal is normalized, so e can be 0 or negative.
    void unpack(int32_t& e, uint128& sig) const {
        e = exponent();
        sig = mantissa();
        if (e == 0) {                                   // subnormal: normalize
            const int s = sig.clz() - 15;
            sig <<= s;
            e = 1 - s;
        }
        else
            sig |= IMPLICIT_ONE;
    }

    /// @brief x >> n, with bit 0 set if any shifted-out bit was set (sticky bit).
    static uint128 shift_right_jam(const uint128& x, int n) {
        if (n <= 0) return x;
        if (n >= 128) return uint128(x.is_zero() ? 0u : 1u);
        const uint128 r = x >> n;
        return (r << n) != x ? (r | uint128(1)) : r;
    }

    /// @brief Round and pack: value = sig / 2^127 * 2^(exp - EXPONENT_BIAS), sig has bit 127 set.
    /// @details The low 15 bits of sig are the round bits; bit 0 includes the sticky bit of anything lost
    ///          before. Rounds to nearest, ties to even. Gives +-inf on overflow and a subnormal or zero
    ///          when exp is below the normal range.
    static float128 round_pack(bool sign, int32_t exp, uint128 sig) {
        if (exp >= 0x7FFF) return infinity(sign);
        if (exp < 1) {                                  // subnormal: same scale as exponent 1
            sig = shift_right_jam(sig, 1 - exp);
            exp = 1;
        }
        uint128 m = sig >> 15;                          // 113 bits (fewer for a subnormal)
        const uint64_t r = sig.low() & 0x7FFF;
        if (r > 0x4000 || (r == 0x4000 && m.is_odd()))
            ++m;
        // (exp - 1) << 112 plus m including its leading bit: a carry out of m (m == 2^113) or a subnormal
        // rounded up to 2^112 moves into the exponent field; at the top it gives the encoding of inf.
        float128 result;
        result.bits = (uint128(uint64_t(exp - 1)) << 112) + m;
        if (sign) result.bits |= SIGN_BIT;
        return result;
    }

    // 256-bit helpers for fma (hi, lo)
    static void shift_right_jam256(uint128& hi, uint128& lo, int n) {
        if (n <= 0) return;
        if (n >= 256) {
            const bool nz = !hi.is_zero() || !lo.is_zero();
            hi = uint128(0); lo = uint128(nz ? 1u : 0u);
            return;
        }
        bool sticky;
        if (n >= 128) {
            sticky = !lo.is_zero() || !(hi << (256 - n)).is_zero();
            lo = hi >> (n - 128);
            hi = uint128(0);
        }
        else {
            sticky = !(lo << (128 - n)).is_zero();
            lo = (lo >> n) | (hi << (128 - n));
            hi >>= n;
        }
        if (sticky) lo |= uint128(1);
    }
    static void shift_left256(uint128& hi, uint128& lo, int n) {
        if (n <= 0) return;
        if (n >= 128) { hi = lo << (n - 128); lo = uint128(0); return; }
        hi = (hi << n) | (lo >> (128 - n));
        lo <<= n;
    }

    /// @brief The value v * 2^scale, rounded to nearest (v may use all 128 bits). v == 0 gives +-0.
    static float128 from_scaled(bool sign, const uint128& v, int32_t scale) {
        if (v.is_zero()) return float128(sign, 0, uint128(0));
        const int lz = v.clz();
        return round_pack(sign, (127 - lz) + scale + EXPONENT_BIAS, v << lz);
    }

    /// @brief The value D * 10^t (D has ndigits decimal digits), rounded to nearest.
    static float128 from_decimal(bool sign, float128_detail::BigUInt D, long t, long ndigits) {
        using float128_detail::BigUInt;
        if (D.is_zero()) return float128(sign, 0, uint128(0));
        const long mag = t + ndigits - 1;               // 10^mag <= value < 10^(mag + 1)
        if (mag > 4932) return infinity(sign);          // above 1e4933 > FLOAT128_MAX
        if (mag < -4967) return float128(sign, 0, uint128(0));  // below 1e-4966 < denorm_min / 2
        if (t >= 0) {                                   // an integer
            D.mul_pow10(t);
            const int L = D.bit_length();
            if (L <= 128) return from_scaled(sign, D.bits128(0), 0);
            uint128 top = D.bits128(L - 128);
            if (D.any_below(L - 128)) top |= uint128(1);   // sticky bit
            return from_scaled(sign, top, L - 128);
        }
        // D / 10^-t: q = floor(D * 2^k / M) has 116 or 117 bits; the remainder gives the sticky bit
        BigUInt M(uint128(1));
        M.mul_pow10(-t);
        const int k = M.bit_length() - D.bit_length() + 116;
        if (k > 0) D.shl(k); else M.shl(-k);
        BigUInt T = M;
        T.shl(117);
        uint128 q(0);
        for (int i = 117; i >= 0; --i) {
            q <<= 1;
            if (BigUInt::cmp(D, T) >= 0) { D.sub(T); q |= uint128(1); }
            T.shr1();
        }
        if (!D.is_zero()) q |= uint128(1);              // sticky bit (well below the rounding position)
        return from_scaled(sign, q, -k);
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
        bits = from_scaled(false, value, 0).bits;      // exact up to 2^113, rounded to nearest above
    }

    // Unsigned constructors
    explicit float128(unsigned char value) : float128(uint128(value)) {}
    explicit float128(unsigned short value) : float128(uint128(value)) {}
    explicit float128(unsigned int value) : float128(uint128(value)) {}
    explicit float128(unsigned long value) : float128(uint128(value)) {}
    explicit float128(unsigned long long value) : float128(uint128(value)) {}

    // Constructor from signed int128 
    explicit float128(const int128& value) {
        const bool negative = value.is_negative();
        const uint128 u(value);                         // two's complement; the magnitude of INT128_MIN is 2^127
        bits = from_scaled(negative, negative ? ~u + uint128(1) : u, 0).bits;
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
        uint64_t d;
        std::memcpy(&d, &value, sizeof(double));
        const bool negative = (d >> 63) != 0;
        const int ed = int((d >> 52) & 0x7FF);
        const uint64_t f = d & ((uint64_t(1) << 52) - 1);
        if (ed == 0x7FF) {                              // inf or NaN
            bits = f != 0 ? nan().bits : infinity().bits;
            if (negative) bits |= SIGN_BIT;
            return;
        }
        // Normal: (2^52 + f) * 2^(ed - 1075); subnormal and zero: f * 2^-1074. Exact.
        const uint64_t m = ed == 0 ? f : (f | (uint64_t(1) << 52));
        bits = from_scaled(negative, uint128(m), (ed == 0 ? 1 : ed) - 1075).bits;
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

        // Digits with an optional decimal point, then an optional exponent; the rest is ignored
        float128_detail::BigUInt D;
        long ndigits = 0, after_point = 0;
        bool found_digit = false, point = false;
        while (pos < s.size()) {
            const char ch = s[pos];
            if (std::isdigit(static_cast<unsigned char>(ch))) {
                found_digit = true;
                if (!D.is_zero() || ch != '0') {        // leading zeros are not counted
                    D.mul_add(10, uint32_t(ch - '0'));
                    ++ndigits;
                }
                if (point) ++after_point;
            }
            else if (ch == '.') {
                if (point)
                    throw std::invalid_argument("multiple decimal points");
                point = true;
            }
            else
                break;
            ++pos;
        }
        if (!found_digit)
            throw std::invalid_argument("no digits in number");

        long dec_exp = 0;
        if (pos < s.size() && (s[pos] == 'e' || s[pos] == 'E')) {
            ++pos;
            bool exp_sign = false;
            if (pos < s.size() && (s[pos] == '-' || s[pos] == '+')) {
                exp_sign = s[pos] == '-';
                ++pos;
            }
            while (pos < s.size() && std::isdigit(static_cast<unsigned char>(s[pos]))) {
                if (dec_exp < 100000000) dec_exp = dec_exp * 10 + (s[pos] - '0');   // beyond: +-inf or +-0 anyway
                ++pos;
            }
            if (exp_sign) dec_exp = -dec_exp;
        }
        // value = D * 10^(dec_exp - after_point), correctly rounded
        *this = from_decimal(sign, D, dec_exp - after_point, ndigits);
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

    // Truncation toward zero through int128 (exact); values outside the type are taken modulo 2^N
    explicit operator char() const { return static_cast<char>(this->to_int128()); }
    explicit operator short() const { return static_cast<short>(this->to_int128()); }
    explicit operator int() const { return static_cast<int>(this->to_int128()); }
    explicit operator long() const { return static_cast<long>(this->to_int128()); }
    explicit operator long long() const { return static_cast<long long>(this->to_int128()); }
    explicit operator unsigned char() const { return static_cast<unsigned char>(this->to_uint128()); }
    explicit operator unsigned short() const { return static_cast<unsigned short>(this->to_uint128()); }
    explicit operator unsigned int() const { return static_cast<unsigned int>(this->to_uint128()); }
    explicit operator unsigned long() const { return static_cast<unsigned long>(this->to_uint128()); }
    explicit operator unsigned long long() const { return static_cast<unsigned long long>(this->to_uint128()); }
    explicit operator float() const { return this->to_float(); }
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
    /// - Fraction field: the most significant fraction bit set (quiet NaN)
    ///
    /// @return A float128 representing a quiet NaN.
    ///
    /// @note Sign bit is zero (positive NaN), but sign is ignored for NaN values.
    /// @see is_nan()
    static float128 nan() {
        return float128(false, 0x7FFF, uint128(0x0000800000000000ull, 0)); // quiet NaN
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

    /// @brief Adds two float128 values using IEEE-754 binary128 semantics.
    ///
    /// The significands are aligned with 14 extra bits and a sticky bit, added or subtracted,
    /// normalized and rounded to nearest (ties to even) by round_pack().
    ///
    /// @param rhs The right-hand side operand to add.
    /// @return The correctly rounded sum.
    ///
    /// @note Special cases:
    /// - NaN + x = NaN, Inf + -Inf = NaN, Inf + x = Inf
    /// - (+0) + (-0) = +0, (-0) + (-0) = -0, x + (-x) = +0
    /// - Overflow gives +-Inf; results below the normal range are subnormal or zero.
    float128 operator+(const float128& rhs) const {
        if (is_nan() || rhs.is_nan())
            return nan();
        if (is_inf() || rhs.is_inf()) {
            if (is_inf() && rhs.is_inf() && sign() != rhs.sign())
                return nan();                           // Inf + -Inf
            return is_inf() ? *this : rhs;
        }
        if (is_zero() && rhs.is_zero())
            return float128(sign() && rhs.sign(), 0, uint128(0));
        if (is_zero()) return rhs;
        if (rhs.is_zero()) return *this;

        int32_t ea, eb;
        uint128 ma, mb;
        unpack(ea, ma);
        rhs.unpack(eb, mb);
        bool sa = sign(), sb = rhs.sign();
        ma <<= 14;                                      // leading bit at 126: 14 extra bits and room for a carry
        mb <<= 14;
        if (ea < eb || (ea == eb && ma < mb)) {         // make |a| >= |b|
            std::swap(ea, eb);
            std::swap(ma, mb);
            std::swap(sa, sb);
        }
        mb = shift_right_jam(mb, ea - eb);

        uint128 m;
        if (sa == sb)
            m = ma + mb;
        else {
            m = ma - mb;
            if (m.is_zero())
                return float128(false, 0, uint128(0)); // exact cancellation: +0
        }
        // value = m / 2^127 * 2^(ea + 1 - bias); normalize m to bit 127
        const int sh = m.clz();
        m <<= sh;
        return round_pack(sa, ea + 1 - sh, m);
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
    /// The exact 226-bit product of the significands is rounded once (round to nearest, ties to even).
    ///
    /// @param rhs The right-hand side operand to multiply.
    /// @return The correctly rounded product.
    ///
    /// @note Special cases:
    /// - NaN * x = NaN, 0 * Inf = NaN
    /// - Inf * x = +-Inf, 0 * x = +-0 (sign = sign(a) xor sign(b))
    /// - Overflow gives +-Inf; results below the normal range are subnormal or zero.
    float128 operator*(const float128& rhs) const {
        if (is_nan() || rhs.is_nan())
            return nan();
        const bool result_sign = sign() != rhs.sign();
        if ((is_inf() && rhs.is_zero()) || (is_zero() && rhs.is_inf()))
            return nan();
        if (is_inf() || rhs.is_inf())
            return infinity(result_sign);
        if (is_zero() || rhs.is_zero())
            return float128(result_sign, 0, uint128(0));

        int32_t ea, eb;
        uint128 ma, mb;
        unpack(ea, ma);
        rhs.unpack(eb, mb);
        uint128 hi, lo;
        multiply_128x128(ma, mb, hi, lo);               // exact product in [2^224, 2^226)
        // Shift the product so its leading bit is bit 255; the low 128 bits become the sticky bit
        const int sh = hi.clz();                        // 30 or 31
        hi = (hi << sh) | (lo >> (128 - sh));
        lo <<= sh;
        if (!lo.is_zero()) hi |= uint128(1);
        return round_pack(result_sign, ea + eb - EXPONENT_BIAS + 31 - sh, hi);
    }

    /// @brief Divides two float128 values using IEEE-754 binary128 semantics.
    ///
    /// A restoring division of the significands gives 128 quotient bits; the remainder sets the
    /// sticky bit. The quotient is rounded once (round to nearest, ties to even).
    ///
    /// @param rhs The right-hand side (divisor).
    /// @return The correctly rounded quotient.
    ///
    /// @note Special cases:
    /// - NaN / x = NaN, x / NaN = NaN, Inf / Inf = NaN, 0 / 0 = NaN
    /// - x / 0 = +-Inf, Inf / x = +-Inf, 0 / x = +-0, x / Inf = +-0 (sign = sign(a) xor sign(b))
    /// - Overflow gives +-Inf; results below the normal range are subnormal or zero.
    float128 operator/(const float128& rhs) const {
        if (is_nan() || rhs.is_nan())
            return nan();
        if ((is_zero() && rhs.is_zero()) || (is_inf() && rhs.is_inf()))
            return nan();
        const bool result_sign = sign() != rhs.sign();
        if (rhs.is_zero() || is_inf())
            return infinity(result_sign);
        if (is_zero() || rhs.is_inf())
            return float128(result_sign, 0, uint128(0));

        int32_t ea, eb;
        uint128 ma, mb;
        unpack(ea, ma);
        rhs.unpack(eb, mb);
        int32_t e = ea - eb + EXPONENT_BIAS;
        if (ma < mb) {                                  // make the quotient lie in [1, 2)
            ma <<= 1;
            --e;
        }
        uint128 q(0), r = ma;
        for (int i = 0; i < 128; ++i) {                 // 128 quotient bits; the first one is 1
            q <<= 1;
            if (r >= mb) {
                r -= mb;
                q |= uint128(1);
            }
            r <<= 1;                                    // r < 2*mb < 2^115 fits
        }
        if (!r.is_zero()) q |= uint128(1);              // sticky bit
        return round_pack(result_sign, e, q);
    }

    /// @brief Square root, correctly rounded (round to nearest, ties to even).
    /// @details The significand is scaled to a 234-bit radicand X and the integer square root is formed two
    ///          bits at a time; the remainder sets the sticky bit.
    ///          sqrt(+-0) = +-0, sqrt(+Inf) = +Inf, sqrt(NaN) and sqrt(x < 0) (including -Inf) are NaN.
    friend float128 sqrt(const float128& x) {
        if (x.is_nan()) return nan();
        if (x.is_zero()) return x;                      // keeps the sign of zero
        if (x.sign()) return nan();                     // negative, including -Inf
        if (x.is_inf()) return x;

        int32_t e;
        uint128 m;
        x.unpack(e, m);                                 // x = m * 2^(e - bias - 112)
        int32_t E = e - EXPONENT_BIAS;
        if (E & 1) {                                    // make the exponent even
            m <<= 1;
            --E;
        }
        // X = m * 2^120 (at most 234 bits), so sqrt(m * 2^-112) = sqrt(X) * 2^-116
        const uint128 xhi = m >> 8, xlo = m << 120;
        uint128 root(0), rem(0);
        for (int i = 127; i >= 0; --i) {                // two bits of X per step, from the top
            const uint128 two = i >= 64 ? (xhi >> (2 * (i - 64))) & uint128(3) : (xlo >> (2 * i)) & uint128(3);
            rem = (rem << 2) | two;
            const uint128 trial = (root << 2) | uint128(1);
            root <<= 1;
            if (rem >= trial) {
                rem -= trial;
                root |= uint128(1);
            }
        }
        uint128 sig = root << 11;                       // root has its leading bit at 116
        if (!rem.is_zero()) sig |= uint128(1);
        return round_pack(false, E / 2 + EXPONENT_BIAS, sig);
    }

    /// @brief Fused multiply-add a*b + c with one rounding (round to nearest, ties to even).
    /// @details The exact product (226 bits) and c are added in 256 bits with a sticky bit, then rounded once.
    /// @note Special IEEE-754 cases: NaN in any operand gives NaN; Inf * 0 gives NaN; Inf*b + c with c an
    ///       infinity of the other sign gives NaN; an exact zero result is +0 unless both a*b and c are -0.
    friend float128 fma(const float128& a, const float128& b, const float128& c) {
        if (a.is_nan() || b.is_nan() || c.is_nan()) return nan();
        const bool sp = a.sign() != b.sign();
        if (a.is_inf() || b.is_inf()) {
            if (a.is_zero() || b.is_zero()) return nan();          // Inf * 0
            if (c.is_inf() && c.sign() != sp) return nan();         // Inf - Inf
            return infinity(sp);
        }
        if (c.is_inf()) return c;
        if (a.is_zero() || b.is_zero()) {
            if (c.is_zero()) return float128(sp && c.sign(), 0, uint128(0));
            return c;
        }
        // Product: 256 bits with the leading bit at 255, value = P / 2^255 * 2^(ep - bias)
        int32_t ea, eb;
        uint128 ma, mb;
        a.unpack(ea, ma);
        b.unpack(eb, mb);
        uint128 phi, plo;
        multiply_128x128(ma, mb, phi, plo);
        const int sh = phi.clz();
        shift_left256(phi, plo, sh);
        int32_t ep = ea + eb - EXPONENT_BIAS + 31 - sh;
        if (c.is_zero()) {
            if (!plo.is_zero()) phi |= uint128(1);
            return round_pack(sp, ep, phi);
        }
        // c in the same form: value = C / 2^255 * 2^(ec - bias)
        int32_t ec;
        uint128 mc;
        c.unpack(ec, mc);
        uint128 chi = mc << 15, clo(0);
        bool sc = c.sign();
        // Let X be the larger magnitude, Y the smaller
        const bool c_larger = ec > ep || (ec == ep && (chi > phi || (chi == phi && clo > plo)));
        uint128 xhi = c_larger ? chi : phi, xlo = c_larger ? clo : plo;
        uint128 yhi = c_larger ? phi : chi, ylo = c_larger ? plo : clo;
        const int32_t ex = c_larger ? ec : ep, ey = c_larger ? ep : ec;
        const bool sx = c_larger ? sc : sp, sy = c_larger ? sp : sc;
        // One bit of headroom for a carry, then align Y
        shift_right_jam256(xhi, xlo, 1);
        shift_right_jam256(yhi, ylo, 1);
        shift_right_jam256(yhi, ylo, int(std::min<int32_t>(ex - ey, 300)));
        uint128 rhi, rlo;
        if (sx == sy) {
            rlo = xlo + ylo;
            rhi = xhi + yhi + uint128(rlo < xlo ? 1u : 0u);
        }
        else {
            rlo = xlo - ylo;
            rhi = xhi - yhi - uint128(xlo < ylo ? 1u : 0u);
            if (rhi.is_zero() && rlo.is_zero())
                return float128(false, 0, uint128(0)); // exact cancellation: +0
        }
        // value = R / 2^255 * 2^(ex + 1 - bias); normalize R to bit 255 and fold the low half into a sticky bit
        const int lz = rhi.is_zero() ? 128 + rlo.clz() : rhi.clz();
        shift_left256(rhi, rlo, lz);
        if (!rlo.is_zero()) rhi |= uint128(1);
        return round_pack(sx, ex + 1 - lz, rhi);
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
        return rhs < *this;                             // false if either is NaN
    }

    /// @brief Greater-than or equal comparison (>=) for float128 values.
    ///
    /// @param rhs The right-hand side operand.
    /// @return true if *this is greater than or equal to rhs.
    bool operator>=(const float128& rhs) const {
        return rhs < *this || *this == rhs;             // false if either is NaN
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

    void extract_components(bool& negative, int64_t& exponent, uint128& significand) const {
        negative = sign(); // = bool(unsigned int(bits >> 127));
        uint16_t exp_bits = uint16_t(static_cast<unsigned int>(bits >> 112) & 0x7FFF);
        significand = bits & ((uint128(1) << 112) - uint128(1));

        if (exp_bits == 0) {
            exponent = 1 - EXPONENT_BIAS;
        }
        else {
            significand |= uint128(1) << 112; // implicit leading 1
            exponent = int64_t(exp_bits) - EXPONENT_BIAS;
        }
    }

    /// @brief Converts the float128 value to a decimal string with the correctly rounded 34 significant digits.
    ///
    /// The digits come from the exact value (big-integer arithmetic), rounded to nearest with ties to even;
    /// trailing zeros are removed. Format "[sign]digit[.digits]e[sign]exponent", for example "1.2e+1",
    /// "-2.25e-10". Special values: "0", "-0", "inf", "-inf", "NaN".
    ///
    /// @return The decimal string.
    std::string toString() const {
        if (is_nan()) return "NaN";
        if (is_inf()) return sign() ? "-inf" : "inf";
        if (is_zero()) return sign() ? "-0" : "0";

        constexpr size_t max_digits = 34;
        int32_t e;
        uint128 sig;
        unpack(e, sig);
        int32_t s = e - EXPONENT_BIAS - 112;            // |x| = sig * 2^s
        const int tz = sig.ctz();
        sig >>= tz;
        s += tz;
        float128_detail::BigUInt N(sig);
        long decimal_shift = 0;
        if (s >= 0)
            N.shl(s);
        else {
            N.mul_pow5(-s);                             // sig * 2^s = sig * 5^-s * 10^s
            decimal_shift = s;
        }
        std::string digits = N.to_decimal();
        long decimal_exp = long(digits.size()) - 1 + decimal_shift;

        // Round to max_digits, to nearest with ties to even
        if (digits.size() > max_digits) {
            const char next = digits[max_digits];
            const bool rest = digits.find_first_not_of('0', max_digits + 1) != std::string::npos;
            digits.resize(max_digits);
            if (next > '5' || (next == '5' && (rest || ((digits.back() - '0') & 1) != 0))) {
                size_t i = max_digits;
                while (i > 0 && digits[i - 1] == '9') digits[--i] = '0';
                if (i > 0)
                    ++digits[i - 1];
                else {                                  // 999...9 -> 1000...0
                    digits.insert(digits.begin(), '1');
                    digits.pop_back();
                    ++decimal_exp;
                }
            }
        }
        while (digits.size() > 1 && digits.back() == '0')
            digits.pop_back();

        std::string out;
        if (sign()) out += '-';
        out += digits[0];
        if (digits.size() > 1) {
            out += '.';
            out.append(digits, 1, std::string::npos);
        }
        out += decimal_exp >= 0 ? "e+" : "e-";
        out += std::to_string(decimal_exp >= 0 ? decimal_exp : -decimal_exp);
        return out;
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

    /// @brief Multiplies the float128 value by 2 raised to the given exponent, rounded to nearest.
    /// @param x The input float128 number.
    /// @param exp The exponent to apply (x * 2^exp).
    /// @return x * 2^exp; +-inf on overflow, a subnormal or +-0 on underflow.
    friend float128 ldexp(const float128& x, int exp) {
        if (x.is_zero() || !x.is_finite())
            return x;
        int32_t e;
        uint128 sig;
        x.unpack(e, sig);
        const int32_t k = std::max(-40000, std::min(40000, exp));   // beyond this the result is 0 or inf anyway
        return round_pack(x.sign(), e + k, sig << 15);
    }

    /// @brief Decomposes the float128 number into a normalized fraction and binary exponent.
    /// @param x The input float128 number.
    /// @param exp Output parameter to receive the base-2 exponent.
    /// @return A float128 y such that x = y * 2^(*exp) and 0.5 <= |y| < 1.0 (x itself and *exp = 0 if x is
    ///         zero, inf or NaN). Subnormal x is normalized.
    friend float128 frexp(const float128& x, int* exp) {
        if (x.is_zero() || !x.is_finite()) {
            *exp = 0;
            return x;
        }
        int32_t e;
        uint128 sig;
        x.unpack(e, sig);
        *exp = int(e) - EXPONENT_BIAS + 1;
        return float128(x.sign(), EXPONENT_BIAS - 1, sig & FRACTION_MASK);
    }

    /// @brief Computes the floating-point remainder of x / y (fmod), exactly.
    /// @param x The dividend (numerator).
    /// @param y The divisor (denominator).
    /// @return x - trunc(x / y) * y, computed exactly (the result is always representable), with the sign of x.
    friend float128 fmod(const float128& x, const float128& y) {
        if (x.is_nan() || y.is_nan() || y.is_zero() || x.is_inf()) return nan();
        if (y.is_inf() || x.is_zero()) return x;
        int32_t ex, ey;
        uint128 mx, my;
        x.unpack(ex, mx);
        y.unpack(ey, my);
        if (ex < ey || (ex == ey && mx < my)) return x;    // |x| < |y|
        // |x| = mx * 2^(ex - ey) * 2^(ey - bias - 112): reduce mx * 2^(ex - ey) modulo my, one bit at a time
        uint128 r = mx % my;
        for (int32_t i = ey; i < ex; ++i) {
            r <<= 1;
            if (r >= my) r -= my;
        }
        return from_scaled(x.sign(), r, ey - EXPONENT_BIAS - 112);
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
    uint128(0x62E42FEFA39E, 0xF35793C7673007E6)
);

// ln(10) = 2.302585092994045684017991454684364207601101488628772976...
static const float128 FLOAT128_LN10 = float128(
    false,                      // Positive number
    1+float128::EXPONENT_BIAS,             // Biased exponent 
    uint128(0x26bb1bbb5551, 0x582dd4adac5705a6)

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

// sqrt(const float128&) is defined in the class (friend)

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

    // x - trunc(x) is exact. trunc(x + 0.5) is not: 0.5 - 2^-114 + 0.5 rounds to 1.
    const float128 t = trunc(x);
    if (abs(x - t) >= float128(0.5))
        return x.sign() ? t - float128(1) : t + float128(1);
    return t;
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


// ldexp, frexp and fmod are defined in the class (friends)

/// @brief Breaks x into fractional and integer parts (like std::modf).
///
/// Decomposes the float128 value x into an integral part and a fractional part,
/// each having the same sign as x:
///   x = *iptr + return_value
///
/// Special cases:
///  - x is NaN:     *iptr = x, returns NaN
///  - x is +-Inf:    *iptr = x, returns +-0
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
        return float128(x.sign(), 0, uint128(0));   // fractional part = +-0
    }
    // finite case: the fractional part has the sign of x, also when it is zero
    float128 i = trunc(x);
    *iptr = i;
    const float128 f = x - i;
    return f.is_zero() ? float128(x.sign(), 0, uint128(0)) : f;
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
    if (x.is_zero())                                    // the smallest subnormal toward y
        return float128(y.sign(), 0, uint128(1));
    // The magnitudes are ordered like their encodings: one step is +-1 on exponent and fraction together
    // (normal <-> subnormal, MAX -> inf and back included)
    uint128 mag = (uint128(uint64_t(x.exponent())) << 112) | x.mantissa();
    if ((x < y) != x.sign()) ++mag; else --mag;
    return float128(x.sign(), static_cast<unsigned int>(mag >> 112), mag & float128::FRACTION_MASK);
}

// fma(const float128&, const float128&, const float128&) is defined in the class (friend)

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

// ============================================================================================
// Double-float128 arithmetic for the elementary functions
// ============================================================================================
// A value hi + lo with |lo| <= ulp(hi)/2 carries about 226 bits. The error-free transformations
// below are exact because +, -, * and fma of float128 are correctly rounded:
//   two_sum(a, b):  a + b = s + e exactly          two_prod(a, b):  a * b = p + e exactly (e = fma(a, b, -p))
// The functions evaluate in this format and round once at the end, so the result is within
// 0.5 ulp plus a few 2^-100 ulp of the exact value (in practice correctly rounded).
namespace float128_detail {
    constexpr int B = float128::EXPONENT_BIAS;

    struct dd {
        float128 hi, lo;
        dd(const float128& h, const float128& l) : hi(h), lo(l) {}
        explicit dd(const float128& h) : hi(h), lo() {}
    };

    /// @brief 2^k as a float128 (normal range)
    inline float128 pow2(int k) { return float128(false, static_cast<unsigned int>(k + B), uint128(0)); }

    /// @brief a + b = s + e exactly, for |a| >= |b| or a == 0
    inline dd fast_two_sum(const float128& a, const float128& b) {
        const float128 s = a + b;
        return dd(s, b - (s - a));
    }
    /// @brief a + b = s + e exactly
    inline dd two_sum(const float128& a, const float128& b) {
        const float128 s = a + b, bb = s - a;
        return dd(s, (a - (s - bb)) + (b - bb));
    }
    /// @brief a * b = p + e exactly (no underflow)
    inline dd two_prod(const float128& a, const float128& b) {
        const float128 p = a * b;
        return dd(p, fma(a, b, -p));
    }
    inline dd operator-(const dd& a) { return dd(-a.hi, -a.lo); }
    inline dd operator+(const dd& a, const dd& b) {
        dd s = two_sum(a.hi, b.hi);
        const dd t = two_sum(a.lo, b.lo);
        s = fast_two_sum(s.hi, s.lo + t.hi);
        return fast_two_sum(s.hi, s.lo + t.lo);
    }
    inline dd operator-(const dd& a, const dd& b) { return a + (-b); }
    inline dd operator*(const dd& a, const dd& b) {
        const dd p = two_prod(a.hi, b.hi);
        return fast_two_sum(p.hi, p.lo + (a.hi * b.lo + a.lo * b.hi));
    }
    inline dd operator*(const dd& a, const float128& b) {
        const dd p = two_prod(a.hi, b);
        return fast_two_sum(p.hi, p.lo + a.lo * b);
    }
    inline dd operator/(const dd& a, const dd& b) {
        const float128 q1 = a.hi / b.hi;
        dd r = a - b * q1;
        const float128 q2 = r.hi / b.hi;
        r = r - b * q2;
        const float128 q3 = r.hi / b.hi;
        return fast_two_sum(q1, q2) + dd(q3);
    }
    inline dd dd_ldexp(const dd& a, int k) { return dd(ldexp(a.hi, k), ldexp(a.lo, k)); }
    /// @brief Square root of a > 0
    inline dd dd_sqrt(const dd& a) {
        const float128 s = sqrt(a.hi);
        const dd r = a - two_prod(s, s);
        return fast_two_sum(s, r.hi / (s + s));
    }

    // ln 2, 1/ln 2 and 1/ln 10 to 226 bits
    inline const dd& ln2_dd() {
        static const dd c(float128(false, -1 + B, uint128(0x62E42FEFA39Eull, 0xF35793C7673007E6ull)), float128(true, -117 + B, uint128(0x2A17E1979B31ull, 0xACE93A4EBE5D148Full)));
        return c;
    }
    inline const dd& inv_ln2_dd() {
        static const dd c(float128(false, 0 + B, uint128(0x71547652B82Full, 0xE1777D0FFDA0D23Aull)), float128(false, -114 + B, uint128(0xF4475ABBD546ull, 0xEB4AD2C45928B367ull)));
        return c;
    }
    inline const dd& inv_ln10_dd() {
        static const dd c(float128(false, -2 + B, uint128(0xBCB7B1526E50ull, 0xE32A6AB7555F5A68ull)), float128(true, -116 + B, uint128(0x1E6E08E5CFEDull, 0xD1B2EFEE2E0695D8ull)));
        return c;
    }
    // pi and pi/2 to 226 bits
    inline const dd& pi_dd() {
        static const dd c(float128(false, 1 + B, uint128(0x921FB54442D1ull, 0x8469898CC51701B8ull)), float128(false, -114 + B, uint128(0xCD129024E088ull, 0xA67CC74020BBEA64ull)));
        return c;
    }
    inline const dd& pio2_dd() {
        static const dd c(float128(false, 0 + B, uint128(0x921FB54442D1ull, 0x8469898CC51701B8ull)), float128(false, -115 + B, uint128(0xCD129024E088ull, 0xA67CC74020BBEA64ull)));
        return c;
    }
    /// @brief 1/n! for n = 0..52 to 226 bits
    inline const dd* inv_factorial() {
        static const dd c[53] = {
            dd(float128(false, 0 + B, uint128(0)), float128()),
            dd(float128(false, 0 + B, uint128(0)), float128()),
            dd(float128(false, -1 + B, uint128(0)), float128()),
            dd(float128(false, -3 + B, uint128(0x555555555555ull, 0x5555555555555555ull)), float128(false, -117 + B, uint128(0x555555555555ull, 0x5555555555555555ull))),
            dd(float128(false, -5 + B, uint128(0x555555555555ull, 0x5555555555555555ull)), float128(false, -119 + B, uint128(0x555555555555ull, 0x5555555555555555ull))),
            dd(float128(false, -7 + B, uint128(0x111111111111ull, 0x1111111111111111ull)), float128(false, -123 + B, uint128(0x111111111111ull, 0x1111111111111111ull))),
            dd(float128(false, -10 + B, uint128(0x6C16C16C16C1ull, 0x6C16C16C16C16C17ull)), float128(true, -125 + B, uint128(0xF49F49F49F49ull, 0xF49F49F49F49F49Full))),
            dd(float128(false, -13 + B, uint128(0xA01A01A01A01ull, 0xA01A01A01A01A01Aull)), float128(false, -133 + B, uint128(0xA01A01A01A01ull, 0xA01A01A01A01A01Aull))),
            dd(float128(false, -16 + B, uint128(0xA01A01A01A01ull, 0xA01A01A01A01A01Aull)), float128(false, -136 + B, uint128(0xA01A01A01A01ull, 0xA01A01A01A01A01Aull))),
            dd(float128(false, -19 + B, uint128(0x71DE3A556C73ull, 0x38FAAC1C88E50017ull)), float128(false, -135 + B, uint128(0xDE3A556C7338ull, 0xFAAC1C88E500171Eull))),
            dd(float128(false, -22 + B, uint128(0x27E4FB7789F5ull, 0xC72EF016D3EA6679ull)), float128(true, -138 + B, uint128(0xB49E220FA3D2ull, 0x6AA982C5AF3320B5ull))),
            dd(float128(false, -26 + B, uint128(0xAE64567F544Eull, 0x38FE747E4B837DC7ull)), float128(false, -142 + B, uint128(0xE202B72F11B6ull, 0xAAAC590F0129FEF9ull))),
            dd(float128(false, -29 + B, uint128(0x1EED8EFF8D89ull, 0x7B544DA987ACFE85ull)), float128(true, -143 + B, uint128(0x04FF8C22D261ull, 0x8E389BD2D523AAD7ull))),
            dd(float128(false, -33 + B, uint128(0x6124613A86D0ull, 0x97CA38331D23AF68ull)), float128(false, -147 + B, uint128(0x34ECDD5EFD11ull, 0xC71CCA1034C068D1ull))),
            dd(float128(false, -37 + B, uint128(0x93974A8C07C9ull, 0xD20BADF145DFA3E5ull)), float128(true, -153 + B, uint128(0x5732E772568Aull, 0x28A0F69157FE20D9ull))),
            dd(float128(false, -41 + B, uint128(0xAE7F3E733B81ull, 0xF11D8656B0EE8CB0ull)), float128(true, -157 + B, uint128(0x6E142A138F82ull, 0x4D787E78E664674Eull))),
            dd(float128(false, -45 + B, uint128(0xAE7F3E733B81ull, 0xF11D8656B0EE8CB0ull)), float128(true, -161 + B, uint128(0x6E142A138F82ull, 0x4D787E78E664674Eull))),
            dd(float128(false, -49 + B, uint128(0x952C77030AD4ull, 0xA6B2605197771B00ull)), float128(true, -165 + B, uint128(0x588B72E53BC5ull, 0xEE8F86176F6D8E67ull))),
            dd(float128(false, -53 + B, uint128(0x6827863B97D9ull, 0x77BB004886A2C2ABull)), float128(true, -167 + B, uint128(0xA1E61988462Bull, 0xFC1FE4E8C36DADDEull))),
            dd(float128(false, -57 + B, uint128(0x2F49B4681415ull, 0x724CA1EC3B7B9675ull)), float128(true, -171 + B, uint128(0x2A0522F97E75ull, 0xE1CA042253BAAD5Dull))),
            dd(float128(false, -62 + B, uint128(0xE542BA402022ull, 0x507A9CAD2BF8F0BBull)), float128(true, -176 + B, uint128(0x100837F59723ull, 0x02DCD36A1F911561ull))),
            dd(float128(false, -66 + B, uint128(0x71B8EF6DCF57ull, 0x18BEF146FCEE6E45ull)), float128(false, -181 + B, uint128(0x0C243D03ABFBull, 0x695A2B8F0CD9C70Bull))),
            dd(float128(false, -70 + B, uint128(0x0CE396DB7F85ull, 0x29450C90B7F338ECull)), float128(false, -184 + B, uint128(0xD5DEA1D2CA2Cull, 0xE07DE14B4A7DBCBEull))),
            dd(float128(false, -75 + B, uint128(0x761B41316381ull, 0x9D97B8704DD7F628ull)), float128(true, -189 + B, uint128(0x9ECA403EE6B6ull, 0x6E9EC68C1DECE324ull))),
            dd(float128(false, -80 + B, uint128(0xF2CF01972F57ull, 0x7CCA4B4067CA9D8Aull)), float128(false, -195 + B, uint128(0x0339FF58436Eull, 0xD90343DFB032F7A0ull))),
            dd(float128(false, -84 + B, uint128(0x3F3CCDD165FAull, 0x8D4E44A419776F11ull)), float128(true, -198 + B, uint128(0x1DB00035ACFBull, 0x3FAD090019894A5Cull))),
            dd(float128(false, -89 + B, uint128(0x88E85FC6A4E5ull, 0x9A38F2050BA6B015ull)), float128(true, -203 + B, uint128(0xAE6276697270ull, 0x4E5ED0001F6DE55Eull))),
            dd(float128(false, -94 + B, uint128(0xD1AB1C2DCCEAull, 0x320A9A18F15D4277ull)), float128(false, -209 + B, uint128(0xA503A4F316A9ull, 0xF0E65ED04D34650Full))),
            dd(float128(false, -98 + B, uint128(0x0A18A2635085ull, 0xD373C5C51C354A8Dull)), float128(false, -212 + B, uint128(0x0A9353B32B0Bull, 0xFBAF88CDCCEA6604ull))),
            dd(float128(false, -103 + B, uint128(0x259F98B4358Aull, 0xD7ABE30E7766F129ull)), float128(false, -219 + B, uint128(0xD666F5D9049Eull, 0xD27987F64AA97BA8ull))),
            dd(float128(false, -108 + B, uint128(0x3932C5047D60ull, 0xE60CADED4C2989C5ull)), float128(false, -222 + B, uint128(0xD2C61F6D124Cull, 0x7C64ACCA360B0FE9ull))),
            dd(float128(false, -113 + B, uint128(0x434D2E783F5Bull, 0xC42E1EE46FA6BFC4ull)), float128(true, -227 + B, uint128(0xBB1274349245ull, 0xB12476ED33917BF7ull))),
            dd(float128(false, -118 + B, uint128(0x434D2E783F5Bull, 0xC42E1EE46FA6BFC4ull)), float128(true, -232 + B, uint128(0xBB1274349245ull, 0xB12476ED33917BF7ull))),
            dd(float128(false, -123 + B, uint128(0x3981254DD0D5ull, 0x1B5382CDFFA97422ull)), float128(false, -237 + B, uint128(0xF54370492495ull, 0xA1CD20123A99B656ull))),
            dd(float128(false, -128 + B, uint128(0x2710231C0FD7ull, 0xA13F8A2B4AF9D6B7ull)), float128(false, -245 + B, uint128(0x910AD4F98BEEull, 0x2BAE1EA75EDFB73Eull))),
            dd(float128(false, -133 + B, uint128(0x0DC59C716D91ull, 0xF2833C7F5A7E0624ull)), float128(true, -247 + B, uint128(0x31409733F002ull, 0x09A2F52EB3542593ull))),
            dd(float128(false, -139 + B, uint128(0xDF983290C2CAull, 0x92B06B8D12A7275Cull)), float128(true, -255 + B, uint128(0x5E3D16C6AAB9ull, 0x281508688972D24Bull))),
            dd(float128(false, -144 + B, uint128(0x9EC8D1C94E85ull, 0xAF4C78B15C3D89D3ull)), float128(true, -261 + B, uint128(0x8069AADB1977ull, 0x9F46F9C993CD876Dull))),
            dd(float128(false, -149 + B, uint128(0x5D4ACB9C0C3Aull, 0xAE913D370A4EC4E8ull)), float128(true, -263 + B, uint128(0xD79F555A6E78ull, 0x619BAE810215A277ull))),
            dd(float128(false, -154 + B, uint128(0x1E99449A4BACull, 0xDE0104476AEB4C3Bull)), float128(true, -268 + B, uint128(0x3433F743A2D8ull, 0xEDA08F2EC6A22968ull))),
            dd(float128(false, -160 + B, uint128(0xCA8ED42A12AEull, 0x3001A07244ABAD2Bull)), float128(true, -274 + B, uint128(0x20532539048Eull, 0x4900E517A436A8A7ull))),
            dd(float128(false, -165 + B, uint128(0x65E61C39D024ull, 0x0C7E25CFD1B1B2DDull)), float128(true, -279 + B, uint128(0x5DE97AB5DE17ull, 0xA31FEAFFB85C9C9Bull))),
            dd(float128(false, -170 + B, uint128(0x10AF527530DEull, 0x836C4D9225DCB90Aull)), float128(true, -284 + B, uint128(0x6C1F9A722F4Eull, 0xF630B30BFA2E2E2Dull))),
            dd(float128(false, -176 + B, uint128(0x95DB45257E51ull, 0x22DCBAE56DEF3720ull)), float128(false, -291 + B, uint128(0xB830CF0B5B5Cull, 0x64A49DA0CFD5C9E5ull))),
            dd(float128(false, -181 + B, uint128(0x272B1B03FEC6ull, 0xA4FD9F327E7F6DE9ull)), float128(true, -297 + B, uint128(0xDCD047354C90ull, 0xE1F94944A3262028ull))),
            dd(float128(false, -187 + B, uint128(0xA3CB87222064ull, 0x78E02C5E91C64CACull)), float128(true, -303 + B, uint128(0x3A0BC5FC28A0ull, 0x8B5729A031FD558Eull))),
            dd(float128(false, -192 + B, uint128(0x240804F65951ull, 0x062CA46E4F25C608ull)), float128(false, -306 + B, uint128(0x2D8EA5EA683Dull, 0x1F6B46AC7CDF1283ull))),
            dd(float128(false, -198 + B, uint128(0x8DA8E0A127EBull, 0x9B78B454D8B628E5ull)), float128(false, -313 + B, uint128(0x55F16CB4DA85ull, 0xC7F322840D444834ull))),
            dd(float128(false, -203 + B, uint128(0x091B406B6FF2ull, 0x67A5CD8DE5CEC5EEull)), float128(false, -319 + B, uint128(0xC7EC90F1235Dull, 0x0A99835ABC5B0AF0ull))),
            dd(float128(false, -209 + B, uint128(0x5A42F0DFEB08ull, 0x5D94A3FD410E1232ull)), float128(true, -324 + B, uint128(0xC6948738B9E2ull, 0x95CFFDCF316680B2ull))),
            dd(float128(false, -215 + B, uint128(0xBB36F6E12CD7ull, 0x8205F0A053453602ull)), float128(false, -329 + B, uint128(0x1A8238D1748Dull, 0xB4999B008439473Cull))),
            dd(float128(false, -220 + B, uint128(0x161872BF7B82ull, 0x33772D91C5D112D4ull)), float128(false, -334 + B, uint128(0x0192F679623Aull, 0xCBABAC8CDF834FD6ull))),
            dd(float128(false, -226 + B, uint128(0x56457989358Cull, 0x8E1C86DACC15037Bull)), float128(false, -340 + B, uint128(0x8BC891D078E5ull, 0xE6FAACFC26C8FFCCull)))
        };
        return c;
    }

    /// @brief e^r - 1 for |r| <= 1, with relative error about 2^-220.
    /// @details r/1024, Taylor series of degree 20, then 10 times expm1(2s) = expm1(s) * (expm1(s) + 2).
    inline dd expm1_dd(const dd& r) {
        if (abs(r.hi) < pow2(-120))                     // r + r^2/2; the next term is below 2^-240 relative
            return r + dd_ldexp(r * r, -1);
        const dd s = dd_ldexp(r, -10);
        const dd* c = inv_factorial();
        dd p = c[20];
        for (int n = 19; n >= 1; --n)
            p = p * s + c[n];
        p = p * s;
        const dd two(float128(2));
        for (int i = 0; i < 10; ++i)
            p = p * (p + two);
        return p;
    }

    /// @brief e^x = v * 2^k with v in about [0.7, 1.42] (x finite, |x| below about 12000).
    inline dd exp_reduce(const dd& x, int& k) {
        k = static_cast<int>(std::nearbyint(static_cast<double>(x.hi) * 1.4426950408889634));
        const dd r = x - ln2_dd() * float128(k);
        return expm1_dd(r) + dd(float128(1));
    }

    /// @brief e^a - 1 for 0 <= a <= 100
    inline dd expm1_pos(const float128& a) {
        if (a <= float128(1)) return expm1_dd(dd(a));
        int k;
        const dd v = exp_reduce(dd(a), k);
        return dd_ldexp(v, k) - dd(float128(1));
    }

    /// @brief v * 2^k rounded once to float128 (v > 0 about 1; subnormal results and overflow included).
    inline float128 round_scaled(const dd& v, int k) {
        int e;
        frexp(v.hi, &e);                                // v.hi = m * 2^e, m in [0.5, 1)
        if (e - 1 + k >= 1 - B)                         // normal result (or overflow): scaling the rounded hi is exact
            return ldexp(v.hi, k);
        // Subnormal result: a = v.hi * 2^k rounded to the subnormal grid; R = v - a * 2^-k is the rest (exact
        // up to v.lo), and half the grid spacing is 2^(-16495 - k) in units of v
        float128 a = ldexp(v.hi, k);
        const float128 R = (v.hi - ldexp(a, -k)) + v.lo;
        const float128 half = ldexp(float128(1), -16495 - k);
        const float128 ar = abs(R);
        if (ar > half || (ar == half && a.mantissa().is_odd()))
            a = nextafter(a, R.sign() ? float128::infinity(true) : float128::infinity());
        return a;
    }

    /// @brief log(1 + t) for |t| <= 0.42, with relative error about 2^-215.
    /// @details Two Newton steps on e^y = 1 + t from the double log1p: w = (1 + t) e^-y - 1, y += w - w^2/2.
    inline dd log1p_small(const dd& t) {
        if (t.hi.is_zero()) return t;
        dd y(float128(std::log1p(static_cast<double>(t.hi))));
        for (int i = 0; i < 2; ++i) {
            const dd em = expm1_dd(-y);
            const dd w = t + em + t * em;
            y = y + w - dd_ldexp(w * w, -1);
        }
        return y;
    }

    /// @brief log(w) for w > 0 finite: w = m * 2^e with m in [sqrt(1/2), sqrt(2)), log(w) = e ln 2 + log1p(m - 1).
    /// @param e Receives the exponent, t the value m - 1, so callers can build log2 and log10.
    inline dd log_parts(const dd& w, int& e, dd& t) {
        frexp(w.hi, &e);
        dd m = dd_ldexp(w, -e);                         // [0.5, 1)
        if (m.hi < float128(0.70710678118654752)) {
            m = dd_ldexp(m, 1);
            --e;
        }
        t = m - dd(float128(1));                        // m.hi - 1 is exact
        return log1p_small(t);
    }
    inline dd log_dd(const dd& w) {
        int e;
        dd t(float128(0));
        const dd l = log_parts(w, e, t);
        return ln2_dd() * float128(e) + l;
    }
    /// @brief log(1 + u) for u > -1
    inline dd log1p_dd(const dd& u) {
        if (abs(u.hi) < float128(0.25)) return log1p_small(u);
        return log_dd(u + dd(float128(1)));
    }

    /// @brief 2/pi with 17152 bits after the binary point, most significant word first (bit j has weight 2^-j)
    inline const uint32_t* two_over_pi_bits() {
        static const uint32_t t[536] = {
            0xA2F9836Eu, 0x4E441529u, 0xFC2757D1u, 0xF534DDC0u, 0xDB629599u, 0x3C439041u, 0xFE5163ABu, 0xDEBBC561u,
            0xB7246E3Au, 0x424DD2E0u, 0x06492EEAu, 0x09D1921Cu, 0xFE1DEB1Cu, 0xB129A73Eu, 0xE88235F5u, 0x2EBB4484u,
            0xE99C7026u, 0xB45F7E41u, 0x3991D639u, 0x835339F4u, 0x9C845F8Bu, 0xBDF9283Bu, 0x1FF897FFu, 0xDE05980Fu,
            0xEF2F118Bu, 0x5A0A6D1Fu, 0x6D367ECFu, 0x27CB09B7u, 0x4F463F66u, 0x9E5FEA2Du, 0x7527BAC7u, 0xEBE5F17Bu,
            0x3D0739F7u, 0x8A5292EAu, 0x6BFB5FB1u, 0x1F8D5D08u, 0x56033046u, 0xFC7B6BABu, 0xF0CFBC20u, 0x9AF4361Du,
            0xA9E39161u, 0x5EE61B08u, 0x6599855Fu, 0x14A06840u, 0x8DFFD880u, 0x4D732731u, 0x06061556u, 0xCA73A8C9u,
            0x60E27BC0u, 0x8C6B47C4u, 0x19C367CDu, 0xDCE8092Au, 0x8359C476u, 0x8B961CA6u, 0xDDAF44D1u, 0x5719053Eu,
            0xA5FF0705u, 0x3F7E33E8u, 0x32C2DE4Fu, 0x98327DBBu, 0xC33D26EFu, 0x6B1E5EF8u, 0x9F3A1F35u, 0xCAF27F1Du,
            0x87F12190u, 0x7C7C246Au, 0xFA6ED577u, 0x2D30433Bu, 0x15C614B5u, 0x9D19C3C2u, 0xC4AD414Du, 0x2C5D000Cu,
            0x467D862Du, 0x71E39AC6u, 0x9B006233u, 0x7CD2B497u, 0xA7B4D555u, 0x37F63ED7u, 0x1810A3FCu, 0x764D2A9Du,
            0x64ABD770u, 0xF87C6357u, 0xB07AE715u, 0x175649C0u, 0xD9D63B38u, 0x84A7CB23u, 0x24778AD6u, 0x23545AB9u,
            0x1F001B0Au, 0xF1DFCE19u, 0xFF319F6Au, 0x1E666157u, 0x9947FBACu, 0xD87F7EB7u, 0x652289E8u, 0x3260BFE6u,
            0xCDC4EF09u, 0x366CD43Fu, 0x5DD7DE16u, 0xDE3B5892u, 0x9BDE2822u, 0xD2E88628u, 0x4D58E232u, 0xCAC616E3u,
            0x08CB7DE0u, 0x50C017A7u, 0x1DF35BE0u, 0x1834132Eu, 0x62128301u, 0x48835B8Eu, 0xF57FB0ADu, 0xF2E91E43u,
            0x4A48D367u, 0x10D8DDAAu, 0x425FAECEu, 0x616AA428u, 0x0AB499D3u, 0xF2A6067Fu, 0x775C83C2u, 0xA3883C61u,
            0x78738A5Au, 0x8CAFBDD7u, 0x6F63A62Du, 0xCBBFF4EFu, 0x818D67C1u, 0x2645CA55u, 0x36D9CAD2u, 0xA8288D61u,
            0xC277C912u, 0x1426049Bu, 0x4612C459u, 0xC444C5C8u, 0x91B24DF3u, 0x1700AD43u, 0xD4E54929u, 0x10D5FDFCu,
            0xBE00CC94u, 0x1EEECE70u, 0xF53E1380u, 0xF1ECC3E7u, 0xB328F8C7u, 0x9405933Eu, 0x71C1B309u, 0x2EF3450Bu,
            0x9C12887Bu, 0x20AB9FB5u, 0x2EC29247u, 0x2F327B6Du, 0x550C90A7u, 0x721FE76Bu, 0x96CB314Au, 0x1679E279u,
            0x4189DFF4u, 0x9794E884u, 0xE6E29731u, 0x996BED88u, 0x365F5F0Eu, 0xFDBBB49Au, 0x486CA467u, 0x42727132u,
            0x5D8DB815u, 0x9F09E5BCu, 0x25318D39u, 0x74F71C05u, 0x30010C0Du, 0x68084B58u, 0xEE2C90AAu, 0x4702E774u,
            0x24D6BDA6u, 0x7DF77248u, 0x6EEF169Fu, 0xA6948EF6u, 0x91B45153u, 0xD1F20ACFu, 0x3398207Eu, 0x4BF56863u,
            0xB25F3EDDu, 0x035D407Fu, 0x89852952u, 0x55C06437u, 0x10D86D32u, 0x4832754Cu, 0x5BD4714Eu, 0x6E5445C1u,
            0x090B69F5u, 0x2AD56614u, 0x9D072750u, 0x045DDB3Bu, 0xB4C576EAu, 0x17F9877Du, 0x6B49BA27u, 0x1D296996u,
            0xACCCC654u, 0x14AD6AE2u, 0x9089D988u, 0x50722CBEu, 0xA4049407u, 0x777030F3u, 0x27FC00A8u, 0x71EA49C2u,
            0x663DE064u, 0x83DD9797u, 0x3FA3FD94u, 0x438C860Du, 0xDE41319Du, 0x39928C70u, 0xDDE7B717u, 0x3BDF082Bu,
            0x3715A080u, 0x5C93805Au, 0x921110D8u, 0xE80FAF80u, 0x6C4BFFDBu, 0x0F903876u, 0x185915A5u, 0x62BBCB61u,
            0xB989C7BDu, 0x401004F2u, 0xD2277549u, 0xF6B6EBBBu, 0x22DBAA14u, 0x0A2F2689u, 0x76836433u, 0x3B091A94u,
            0x0EAA3A51u, 0xC2A31DAEu, 0xEDAF1226u, 0x5C4DC26Du, 0x9C7A2D97u, 0x56C0833Fu, 0x03F6F009u, 0x8C402B99u,
            0x316D07B4u, 0x3915200Cu, 0x5BC3D8C4u, 0x92F54BADu, 0xC6A5CA4Eu, 0xCD37A736u, 0xA9E69492u, 0xAB6842DDu,
            0xDE6319EFu, 0x8C76528Bu, 0x6837DBFCu, 0xABA1AE31u, 0x15DFA1AEu, 0x00DAFB0Cu, 0x664D64B7u, 0x05ED3065u,
            0x29BF5657u, 0x3AFF47B9u, 0xF96AF3BEu, 0x75DF9328u, 0x3080ABF6u, 0x8C6615CBu, 0x040622FAu, 0x1DE4D9A4u,
            0xB33D8F1Bu, 0x5709CD36u, 0xE9424EA4u, 0xBE13B523u, 0x331AAAF0u, 0xA8654FA5u, 0xC1D20F3Fu, 0x0BCD785Bu,
            0x76F92304u, 0x8B7B7217u, 0x8953A6C6u, 0xE26E6F00u, 0xEBEF584Au, 0x9BB7DAC4u, 0xBA66AACFu, 0xCF761D02u,
            0xD12DF1B1u, 0xC1998C77u, 0xADC3DA48u, 0x86A05DF7u, 0xF480C62Fu, 0xF0AC9AECu, 0xDDBC5C3Fu, 0x6DDED01Fu,
            0xC790B6DBu, 0x2A3A25A3u, 0x9AAF0093u, 0x53AD0457u, 0xB6B42D29u, 0x7E804BA7u, 0x07DA0EAAu, 0x76A1597Bu,
            0x2A12162Du, 0xB7DCFDE5u, 0xFAFEDB89u, 0xFDBE896Cu, 0x76E4FCA9u, 0x0670803Eu, 0x156E85FFu, 0x87FD073Eu,
            0x28336761u, 0x86182AEAu, 0xBD4DAFE7u, 0xB36E6D8Fu, 0x3967955Bu, 0xBF3148D7u, 0x8416DF30u, 0x432DC735u,
            0x6125CE70u, 0xC9B8CB30u, 0xFD6CBFA2u, 0x00A4E46Cu, 0x05A0DD5Au, 0x476F21D2u, 0x1262845Cu, 0xB9496170u,
            0xE0566B01u, 0x52993755u, 0x50B7D51Eu, 0xC4F1335Fu, 0x6E13E430u, 0x5DA92E85u, 0xC3B21D36u, 0x32A1A4B7u,
            0x08D4B1EAu, 0x21F716E4u, 0x698F77FFu, 0x2780030Cu, 0x2D408DA0u, 0xCD4F99A5u, 0x20D3A2B3u, 0x0A5D2F42u,
            0xF9B4CBDAu, 0x11D0BE7Du, 0xC1DB9BBDu, 0x17AB81A2u, 0xCA5C6A08u, 0x17552E55u, 0x0027F014u, 0x7F8607E1u,
            0x640B148Du, 0x4196DEBEu, 0x872AFDDAu, 0xB6256B34u, 0x897BFEF3u, 0x059EBFB9u, 0x4F6A68A8u, 0x2A4A5AC4u,
            0x4FBCF82Du, 0x985AD795u, 0xC7F48D4Du, 0x0DA63A20u, 0x5F57A4B1u, 0x3F149538u, 0x800120CCu, 0x86DD71B6u,
            0xDEC9F560u, 0xBF11654Du, 0x6B0701ACu, 0xB08CD0C0u, 0xB2485551u, 0x0EFB1EC3u, 0x72953B06u, 0xA33540C0u,
            0x7BDC06CCu, 0x45E0FA29u, 0x4EC8CAD6u, 0x41F3E8DEu, 0x647CD864u, 0x9B31BED9u, 0xC397A4D4u, 0x5877C5E3u,
            0x6913DAF0u, 0x3C3ABA46u, 0x18465F75u, 0x55F5BDD2u, 0xC6926E5Du, 0x2EACED44u, 0x0E423E1Cu, 0x87C461E9u,
            0xFD29F3D6u, 0xE7CA7C22u, 0x35916FC5u, 0xE0088DD7u, 0xFFE26A6Eu, 0xC6FDB0C1u, 0x0893745Du, 0x7CB2AD6Bu,
            0x9D6ECD7Bu, 0x723E6A11u, 0xC6A9CFF7u, 0xDF7329BAu, 0xC9B55100u, 0xB70DB2E2u, 0x24BA7460u, 0x7DE58AD8u,
            0x742C150Du, 0x0C188194u, 0x667E1629u, 0x01767A9Fu, 0xBEFDFDEFu, 0x4556367Eu, 0xD913D9ECu, 0xB9BA8BFCu,
            0x97C427A8u, 0x31C36EF1u, 0x36C59456u, 0xA8D8B5A8u, 0xB40ECCCFu, 0x2D891234u, 0x576F8956u, 0x2CE3CE99u,
            0xB920D6AAu, 0x5E6B9C2Au, 0x3ECC5F11u, 0x4A0BFDFBu, 0xF4E16D3Bu, 0x8E2C86E2u, 0x84D4E9A9u, 0xB4FCD1EEu,
            0xEFC9352Eu, 0x61392F44u, 0x2138C8D9u, 0x1B0AFC81u, 0x6A4AFBD8u, 0x1C2F84B4u, 0x538C994Eu, 0xCC2254DCu,
            0x552AD6C6u, 0xC096190Bu, 0xB8701A64u, 0x9569605Au, 0x26EE523Fu, 0x0F117F11u, 0xB5F4F5CBu, 0xFC2DBC34u,
            0xEEBC34CCu, 0x5DE8605Eu, 0xDD9B8E67u, 0xEF3392B8u, 0x17C99B58u, 0x61BC57E1u, 0xC6835110u, 0x3ED84871u,
            0xDDDD1C2Du, 0xA118AF46u, 0x2C21D7F3u, 0x59987AD9u, 0xC0549EFAu, 0x864FFC06u, 0x56AE79E5u, 0x36228922u,
            0xAD38DC93u, 0x67AAE855u, 0x3826829Bu, 0xE7CAA40Du, 0x51B13399u, 0x0ED7A948u, 0x0569F0B2u, 0x65A7887Fu,
            0x974C8836u, 0xD1F9B392u, 0x214A827Bu, 0x21CF98DCu, 0x9F405547u, 0xDC3A74E1u, 0x42EB67DFu, 0x9DFE5FD4u,
            0x5EA4677Bu, 0x7AACBAA2u, 0xF6552388u, 0x2B55BA41u, 0x086E5986u, 0x2A218347u, 0x39E6E389u, 0xD49EE540u,
            0xFB49E956u, 0xFFCA0F1Cu, 0x8A59C52Bu, 0xFA94C5C1u, 0xD3CFC50Fu, 0xAE5ADB86u, 0xC5476243u, 0x853B8621u,
            0x94792C87u, 0x61107B4Cu, 0x2A1A2C80u, 0x12BF4390u, 0x2688893Cu, 0x78E4C4A8u, 0x7BDBE5C2u, 0x3AC4EAF4u,
            0x268A67F7u, 0xBF920D2Bu, 0xA365B193u, 0x3D0B7CBDu, 0xDC51A463u, 0xDD27DDE1u, 0x6919949Au, 0x9529A828u,
            0xCE68B4EDu, 0x09209F44u, 0xCA984E63u, 0x8270237Cu, 0x7E32B90Fu, 0x8EF5A7E7u, 0x561408F1u, 0x212A9DB5u,
            0x4D7E6F51u, 0x19A5ABF9u, 0xB5D6DF82u, 0x61DD9602u, 0x36169F3Au, 0xC4A1A283u, 0x6DED727Au, 0x8D39A9B8u,
            0x825C326Bu, 0x5B2746EDu, 0x34007700u, 0xD255F4FCu, 0x4D590180u, 0x71E0E13Fu, 0x89B295F3u, 0x64A8F1AEu,
            0xA74B38FCu, 0x4CEAB2BBu, 0x47270BABu, 0xC3A734BAu, 0x6052DD34u, 0xF8563AEBu, 0x7E8A31BBu, 0x365895B7u,
            0x47F7A994u, 0xC3AAD392u, 0x251E7F3Eu, 0xD8974EBBu, 0xA94FD8AEu, 0x01E661B4u, 0x393D8EA5u, 0x23AA3306u,
        };
        return t;
    }

    /// @brief Bits j0..j1 (weights 2^-j0 .. 2^-j1) of 2/pi as an integer, bit j1 at position 0.
    inline BigUInt two_over_pi_window(int j0, int j1) {
        const uint32_t* t = two_over_pi_bits();
        const int a = (j0 - 1) / 32, b = (j1 - 1) / 32;  // the words holding bits j0 and j1
        BigUInt w;
        w.w.resize(size_t(b - a + 1));
        for (int i = a; i <= b; ++i) w.w[size_t(b - i)] = t[i];
        w.shr(32 * b + 32 - j1);                        // w held bits 32a+1 .. 32b+32
        w.keep_low(j1 - j0 + 1);
        return w;
    }

    /// @brief Payne-Hanek reduction: |x| = k pi/2 + r with |r| <= pi/4, for finite |x| >= pi/4 (|x| = ax).
    /// @details ax * 2/pi is formed exactly from the bits of 2/pi that matter: bits above weight 2^-(s-1) give
    ///          multiples of 4 (ax = m 2^s with m an integer) and bits below 2^-(s+745) are below 2^-630. The
    ///          fraction keeps 745 bits, so r has more than 400 correct bits even when ax is very close to a
    ///          multiple of pi/2. @param k Receives k mod 4. @return r in double-float128.
    inline dd reduce_pio2(const float128& ax, int& k) {
        constexpr int F = 745;
        const uint128 m = ax.mantissa() | float128::IMPLICIT_ONE;
        const int s = ax.exponent() - B - 112;          // ax = m * 2^s
        const int j1 = s + F, j0 = std::max(1, s - 1);
        const BigUInt P = two_over_pi_window(j0, j1).mul128(m);   // ax * 2/pi = P * 2^-F (mod 4)
        k = int(P.get32(F) & 3u);
        BigUInt f = P;
        f.keep_low(F);
        bool negative = false;
        if ((P.get32(F - 1) & 1u) != 0) {               // fraction >= 1/2: use fraction - 1 and k + 1
            BigUInt top;
            top.w.assign(size_t(F / 32 + 1), 0u);
            top.w[F / 32] = 1u << (F % 32);             // 2^F
            top.sub(f);
            f = top;
            negative = true;
            k = (k + 1) & 3;
        }
        // |fraction| = f * 2^-F as double-float128, from four 64-bit pieces below its top bit
        int L = f.bit_length();
        int scale = -F;
        if (L < 256) { f.shl(256 - L); scale -= 256 - L; L = 256; }
        const uint128 a = f.bits128(L - 128), b = f.bits128(L - 256);
        const dd v = dd(ldexp(float128(a.high()), L - 64 + scale)) + dd(ldexp(float128(a.low()), L - 128 + scale))
            + dd(ldexp(float128(b.high()), L - 192 + scale)) + dd(ldexp(float128(b.low()), L - 256 + scale));
        const dd r = v * pio2_dd();
        return negative ? -r : r;
    }

    /// @brief sin(r) and cos(r) for |r| <= 0.8 (Taylor series to r^52, relative error about 2^-220). Either pointer may be null.
    inline void sincos_dd(const dd& r, dd* sn, dd* cs) {
        const dd r2 = r * r;
        const dd* f = inv_factorial();
        if (sn != nullptr) {
            dd p = f[51];
            for (int n = 49; n >= 1; n -= 2) p = f[n] - r2 * p;
            *sn = r * p;
        }
        if (cs != nullptr) {
            dd p = f[52];
            for (int n = 50; n >= 0; n -= 2) p = f[n] - r2 * p;
            *cs = p;
        }
    }

    /// @brief atan(t) for 0 <= t <= 1: one Newton correction of the double atan,
    ///        y = y0 + atan(d) with d = (t cos y0 - sin y0)/(cos y0 + t sin y0) (|d| < 2^-50, atan(d) = d - d^3/3).
    inline dd atan_core(const dd& t) {
        const dd third = dd_ldexp(inv_factorial()[3], 1);
        if (t.hi < pow2(-60)) return t - t * t * t * third;
        const dd y0(float128(std::atan(static_cast<double>(t.hi))));
        dd sn(float128(0)), cs(float128(0));
        sincos_dd(y0, &sn, &cs);
        const dd d = (t * cs - sn) / (cs + t * sn);
        return y0 + d - d * d * d * third;
    }
    /// @brief atan(t) for t >= 0 (pi/2 - atan(1/t) above 1)
    inline dd atan_dd(const dd& t) {
        if (t.hi > float128(1)) return pio2_dd() - atan_core(dd(float128(1)) / t);
        return atan_core(t);
    }
} // namespace float128_detail

/// @brief Computes the exponential function e^x.
/// @details e^x = 2^k * e^r with r = x - k ln 2 (ln 2 to 226 bits), e^r from the Taylor series of e^(r/1024)
///          squared 10 times, all in double-float128; one rounding at the end (subnormal results included).
/// @param x The float128 input value.
/// @return e^x; +inf above about 11356.5, +0 below about -11433.5.
inline float128 exp(const float128& x) {
    using namespace float128_detail;
    if (x.is_nan()) return x;
    if (x.is_inf()) return x.sign() ? float128(0) : x;
    if (x > float128(11357)) return float128::infinity();
    if (x < float128(-11434)) return float128(0);
    if (abs(x) < pow2(-120)) return float128(1) + x;   // e^x = 1 + x + x^2/2: the last term cannot change the rounding
    int k;
    const dd v = exp_reduce(dd(x), k);
    return round_scaled(v, k);
}

/// @brief Computes the natural logarithm.
/// @details x = m * 2^e with m in [sqrt(1/2), sqrt(2)); log(x) = e ln 2 + log1p(m - 1), where log1p comes from
///          two Newton steps on the exponential in double-float128. Accurate near 1 as well.
/// @return log(x); -inf for +-0, NaN for x < 0, +inf for +inf.
inline float128 log(const float128& x) {
    using namespace float128_detail;
    if (x.is_nan()) return x;
    if (x.is_zero()) return float128::infinity(true);
    if (x.sign()) return float128::nan();
    if (x.is_inf()) return x;
    if (x == float128(1)) return float128(0);
    return log_dd(dd(x)).hi;
}

/// @brief Computes the base-10 logarithm: log(x) * (1/ln 10) in double-float128 (log10(10^k) = k exactly).
inline float128 log10(const float128& x) {
    using namespace float128_detail;
    if (x.is_nan()) return x;
    if (x.is_zero()) return float128::infinity(true);
    if (x.sign()) return float128::nan();
    if (x.is_inf()) return x;
    if (x == float128(1)) return float128(0);
    return (log_dd(dd(x)) * inv_ln10_dd()).hi;
}

/// @brief Computes the base-2 logarithm: e + log1p(m - 1) / ln 2 (log2(2^k) = k exactly).
inline float128 log2(const float128& x) {
    using namespace float128_detail;
    if (x.is_nan()) return x;
    if (x.is_zero()) return float128::infinity(true);
    if (x.sign()) return float128::nan();
    if (x.is_inf()) return x;
    int e;
    dd t(float128(0));
    const dd l = log_parts(dd(x), e, t);
    return (dd(float128(e)) + l * inv_ln2_dd()).hi;
}

/// @brief Computes x^y (C99 Annex F special cases).
/// @details |x|^y = e^(y log|x|) with log and exp in double-float128, so integer powers that fit are exact and
///          the result is within 0.5 ulp plus a few 2^-100 ulp. Negative x needs an integer y (sign from odd y).
inline float128 pow(const float128& x, const float128& y) {
    using namespace float128_detail;
    const float128 one(1), zero(0), inf = float128::infinity();
    if (y.is_zero()) return one;                        // also pow(NaN, 0)
    if (x == one) return one;                           // also pow(1, NaN)
    if (x.is_nan() || y.is_nan()) return float128::nan();
    const bool y_int = y.is_inf() || trunc(y) == y;
    const bool y_odd = y_int && !y.is_inf() && abs(y) < pow2(113) && !fmod(y, float128(2)).is_zero();
    if (y.is_inf()) {
        const float128 ax = abs(x);
        if (ax == one) return one;                      // pow(-1, +-inf)
        return (ax < one) != y.sign() ? zero : inf;
    }
    if (x.is_zero()) {
        if (y.sign()) return float128::infinity(y_odd && x.sign());
        return y_odd ? x : zero;
    }
    if (x.is_inf()) {
        const bool negative = x.sign() && y_odd;
        if (y.sign()) return negative ? -zero : zero;
        return float128::infinity(negative);
    }
    if (x.sign() && !y_int) return float128::nan();
    const bool negative = x.sign() && y_odd;
    const dd p = log_dd(dd(abs(x))) * y;                // y log|x|
    float128 r;
    if (p.hi > float128(11357)) r = inf;
    else if (p.hi < float128(-11434)) r = zero;
    else {
        int k;
        const dd v = exp_reduce(p, k);
        r = round_scaled(v, k);
    }
    return negative ? -r : r;
}


// Trigonometric functions (double-float128, Payne-Hanek reduction, one rounding at the end)

/// @brief Computes the sine. |x| is reduced to r = |x| - k pi/2 (Payne-Hanek, exact for every |x|), then
///        sin or cos of r by Taylor series in double-float128.
inline float128 sin(const float128& x) {
    using namespace float128_detail;
    if (x.is_nan() || x.is_zero()) return x;
    if (x.is_inf()) return float128::nan();
    const float128 ax = abs(x);
    if (ax < pow2(-60)) return x;                       // sin x = x (1 - x^2/6): rounds to x
    int k = 0;
    dd r(ax);
    if (ax > float128(0.78539816339744828)) r = reduce_pio2(ax, k);
    dd v(float128(0));
    if (k & 1) sincos_dd(r, nullptr, &v); else sincos_dd(r, &v, nullptr);
    const float128 res = (k & 2) ? -v.hi : v.hi;
    return x.sign() ? -res : res;
}

/// @brief Computes the cosine (see sin).
inline float128 cos(const float128& x) {
    using namespace float128_detail;
    if (x.is_nan()) return x;
    if (x.is_inf()) return float128::nan();
    const float128 ax = abs(x);
    if (ax < pow2(-60)) return float128(1);             // 1 - x^2/2 rounds to 1
    int k = 0;
    dd r(ax);
    if (ax > float128(0.78539816339744828)) r = reduce_pio2(ax, k);
    dd v(float128(0));
    if (k & 1) sincos_dd(r, &v, nullptr); else sincos_dd(r, nullptr, &v);
    return (k == 1 || k == 2) ? -v.hi : v.hi;           // cos(r + k pi/2): cos r, -sin r, -cos r, sin r
}

/// @brief Computes the tangent: sin r / cos r, or -cos r / sin r for odd k.
inline float128 tan(const float128& x) {
    using namespace float128_detail;
    if (x.is_nan() || x.is_zero()) return x;
    if (x.is_inf()) return float128::nan();
    const float128 ax = abs(x);
    if (ax < pow2(-60)) return x;                       // tan x = x (1 + x^2/3): rounds to x
    int k = 0;
    dd r(ax);
    if (ax > float128(0.78539816339744828)) r = reduce_pio2(ax, k);
    dd sn(float128(0)), cs(float128(0));
    sincos_dd(r, &sn, &cs);
    const float128 res = (k & 1) ? (-(cs / sn)).hi : (sn / cs).hi;
    return x.sign() ? -res : res;
}

/// @brief Computes the arcsine: atan(|x| / sqrt((1 - |x|)(1 + |x|))), no cancellation near +-1.
inline float128 asin(const float128& x) {
    using namespace float128_detail;
    if (x.is_nan() || x.is_zero()) return x;
    const float128 ax = abs(x);
    if (ax > float128(1)) return float128::nan();
    if (ax == float128(1)) return x.sign() ? -pio2_dd().hi : pio2_dd().hi;
    if (ax < pow2(-60)) return x;                       // asin x = x (1 + x^2/6): rounds to x
    const dd w = two_sum(float128(1), -ax) * two_sum(float128(1), ax);
    const float128 r = atan_dd(dd(ax) / dd_sqrt(w)).hi;
    return x.sign() ? -r : r;
}

/// @brief Computes the arccosine: 2 atan(sqrt((1 - x)/(1 + x))), accurate near 1 and near -1.
inline float128 acos(const float128& x) {
    using namespace float128_detail;
    if (x.is_nan()) return x;
    if (abs(x) > float128(1)) return float128::nan();
    if (x == float128(1)) return float128(0);
    if (x == float128(-1)) return pi_dd().hi;
    return dd_ldexp(atan_dd(dd_sqrt(two_sum(float128(1), -x) / two_sum(float128(1), x))), 1).hi;
}

/// @brief Computes the arctangent: Newton correction of the double atan in double-float128 (pi/2 - atan(1/|x|) above 1).
inline float128 atan(const float128& x) {
    using namespace float128_detail;
    if (x.is_nan() || x.is_zero()) return x;
    const float128 ax = abs(x);
    float128 r;
    if (ax < pow2(-60)) return x;                       // atan x = x (1 - x^2/3): rounds to x
    if (ax > pow2(240)) r = pio2_dd().hi;               // pi/2 - 1/x: pi/2 is 0.23 ulp from its rounded value, far from a tie
    else r = atan_dd(dd(ax)).hi;
    return x.sign() ? -r : r;
}

/// @brief Computes the arctangent of y/x in the correct quadrant (C99 Annex F special cases).
inline float128 atan2(const float128& y, const float128& x) {
    using namespace float128_detail;
    if (y.is_nan() || x.is_nan()) return float128::nan();
    const dd& pi = pi_dd();
    if (y.is_zero()) {
        if (x.sign()) return y.sign() ? -pi.hi : pi.hi; // x = -0, x < 0 or -inf: +-pi
        return y;                                       // x = +0, x > 0 or +inf: +-0
    }
    if (y.is_inf()) {
        float128 r = pio2_dd().hi;
        if (x.is_inf()) r = x.sign() ? (pi * float128(0.75)).hi : dd_ldexp(pi, -2).hi;
        return y.sign() ? -r : r;
    }
    if (x.is_zero()) return y.sign() ? -pio2_dd().hi : pio2_dd().hi;
    if (x.is_inf()) {
        if (x.sign()) return y.sign() ? -pi.hi : pi.hi;
        return float128(y.sign(), 0, uint128(0));
    }
    const float128 ay = abs(y), ax = abs(x);
    if (!x.sign() && ay < ldexp(ax, -120)) return y / x;   // atan t = t (1 - t^2/3): the rounded quotient
    dd a = ay <= ax ? atan_dd(dd(ay) / dd(ax)) : pio2_dd() - atan_dd(dd(ax) / dd(ay));
    if (x.sign()) a = pi - a;
    return y.sign() ? -a.hi : a.hi;
}

/// Hyperbolic functions (double-float128, one rounding at the end)

/// @brief Computes the hyperbolic sine.
/// @details |x| <= 1: (e + e/(e+1))/2 with e = expm1(|x|) (no cancellation); |x| < 80: (E - 1/E)/2;
///          above: e^|x|/2 scaled without intermediate overflow.
inline float128 sinh(const float128& x) {
    using namespace float128_detail;
    if (x.is_nan() || x.is_inf() || x.is_zero()) return x;
    const float128 ax = abs(x);
    if (ax < pow2(-60)) return x;                       // sinh x = x (1 + x^2/6): rounds to x
    float128 r;
    if (ax > float128(11358)) r = float128::infinity();
    else if (ax >= float128(80)) {                      // e^-2|x| is below 2^-230 relative
        int k;
        const dd v = exp_reduce(dd(ax), k);
        r = round_scaled(v, k - 1);
    }
    else if (ax <= float128(1)) {
        const dd e = expm1_dd(dd(ax));
        r = dd_ldexp(e + e / (e + dd(float128(1))), -1).hi;
    }
    else {
        int k;
        const dd v = exp_reduce(dd(ax), k);
        const dd E = dd_ldexp(v, k);
        r = dd_ldexp(E - dd(float128(1)) / E, -1).hi;
    }
    return x.sign() ? -r : r;
}

/// @brief Computes the hyperbolic cosine: (E + 1/E)/2, and e^|x|/2 scaled for |x| >= 80.
inline float128 cosh(const float128& x) {
    using namespace float128_detail;
    if (x.is_nan()) return x;
    if (x.is_inf()) return float128::infinity();
    const float128 ax = abs(x);
    if (ax < pow2(-60)) return float128(1);             // 1 + x^2/2 rounds to 1
    if (ax > float128(11358)) return float128::infinity();
    int k;
    const dd v = exp_reduce(dd(ax), k);
    if (ax >= float128(80)) return round_scaled(v, k - 1);   // e^-2|x| is below 2^-230 relative
    const dd E = dd_ldexp(v, k);
    return dd_ldexp(E + dd(float128(1)) / E, -1).hi;
}

/// @brief Computes the hyperbolic tangent: e/(e + 2) with e = expm1(2|x|); +-1 for |x| >= 40.
inline float128 tanh(const float128& x) {
    using namespace float128_detail;
    if (x.is_nan() || x.is_zero()) return x;
    if (x.is_inf()) return float128(x.sign() ? -1 : 1);
    const float128 ax = abs(x);
    if (ax < pow2(-60)) return x;                       // tanh x = x (1 - x^2/3): rounds to x
    if (ax >= float128(40)) return float128(x.sign() ? -1 : 1);   // 1 - tanh is below 2^-114
    const dd e = expm1_pos(ax + ax);
    const float128 r = (e / (e + dd(float128(2)))).hi;
    return x.sign() ? -r : r;
}

/// @brief Inverse hyperbolic sine: log1p(|x| + x^2/(1 + sqrt(1 + x^2))) (no cancellation), log(2|x|) for |x| > 2^60.
inline float128 asinh(const float128& x) {
    using namespace float128_detail;
    if (x.is_nan() || x.is_inf() || x.is_zero()) return x;
    const float128 ax = abs(x);
    if (ax < pow2(-60)) return x;                       // asinh x = x (1 - x^2/6): rounds to x
    dd r(float128(0));
    if (ax > pow2(60))
        r = log_dd(dd(ax)) + ln2_dd();                  // the next term 1/(4x^2) is below 2^-122
    else {
        const dd a(ax), a2 = two_prod(ax, ax);
        r = log1p_dd(a + a2 / (dd(float128(1)) + dd_sqrt(a2 + dd(float128(1)))));
    }
    return x.sign() ? -r.hi : r.hi;
}

/// @brief Inverse hyperbolic cosine: log1p(t + sqrt(t (t + 2))) with t = x - 1 (accurate near 1), log(2x) for x > 2^60.
inline float128 acosh(const float128& x) {
    using namespace float128_detail;
    if (x.is_nan()) return x;
    if (x < float128(1)) return float128::nan();
    if (x.is_inf()) return x;
    if (x == float128(1)) return float128(0);
    if (x > pow2(60))
        return (log_dd(dd(x)) + ln2_dd()).hi;           // the next term -1/(4x^2) is below 2^-122
    const dd t = two_sum(x, float128(-1));
    return log1p_dd(t + dd_sqrt(t * (t + dd(float128(2))))).hi;
}

/// @brief Inverse hyperbolic tangent: log1p(2|x|/(1 - |x|))/2.
inline float128 atanh(const float128& x) {
    using namespace float128_detail;
    if (x.is_nan() || x.is_zero()) return x;
    const float128 ax = abs(x);
    if (ax > float128(1)) return float128::nan();
    if (ax == float128(1)) return float128::infinity(x.sign());
    if (ax < pow2(-60)) return x;                       // atanh x = x (1 + x^2/3): rounds to x
    const dd a(ax);
    const dd r = dd_ldexp(log1p_dd(dd_ldexp(a, 1) / two_sum(float128(1), -ax)), -1);
    return x.sign() ? -r.hi : r.hi;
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
        static constexpr int digits10 = 33;   // floor((digits - 1) * log10(2))
        static constexpr int max_digits10 = 36;   // ceil(1 + digits * log10(2))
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
        // --- exponent range: 2^(min_exponent - 1) = FLOAT128_MIN, 2^max_exponent > FLOAT128_MAX
        static constexpr int min_exponent = -16381;
        static constexpr int max_exponent = 16384;
        static constexpr int min_exponent10 = -4931;
        static constexpr int max_exponent10 = 4932;
        static constexpr bool             has_denorm_loss = false;

        // --- infinities and NaNs ----------------------------------------------
        static constexpr bool has_infinity = true;
        static constexpr bool has_quiet_NaN = true;
        static constexpr bool has_signaling_NaN = true;
        static float128 infinity()      noexcept { return float128::infinity(); }
        static float128 quiet_NaN()     noexcept { return float128::nan(); }
        static float128 signaling_NaN() noexcept { return float128(false, 0x7FFF, uint128(1)); }
        static constexpr float_round_style round_style = round_to_nearest;

        // --- signedness --------------------------------------------------------
        static constexpr bool is_signed = true;
        static constexpr bool is_integer = false;
        static constexpr bool is_exact = false;
        static constexpr bool is_bounded = true;
        static constexpr bool is_modulo = false;

        // --- IEEE-754 flags ----------------------------------------------------
        static constexpr bool is_iec559 = true;
        static constexpr bool traps = false;
        static constexpr bool tinyness_before = false;
    };
} // namespace std


#endif
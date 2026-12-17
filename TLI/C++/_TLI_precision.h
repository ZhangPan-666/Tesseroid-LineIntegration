#pragma once

#include <array>
#include <cmath>
#include <limits>
#include <utility>

#if defined(_MSC_VER)
#pragma float_control(precise, on, push)
#endif

namespace Tesseroid::detail::near_field {

struct Real {
    double hi = 0.0;
    double lo = 0.0;

    constexpr Real() = default;
    constexpr Real(double high, double low = 0.0) : hi(high), lo(low) {}
    explicit constexpr operator double() const { return hi; }
};

inline Real two_sum(double a, double b) {
    const double sum = a + b;
    const double tail = sum - a;
    return {sum, (a - (sum - tail)) + (b - tail)};
}

inline Real operator+(Real a, Real b) {
    const Real high = two_sum(a.hi, b.hi);
    const Real low = two_sum(a.lo, b.lo);
    const Real combined = two_sum(high.hi, high.lo + low.hi);
    return two_sum(combined.hi, combined.lo + low.lo);
}

inline Real operator+(Real a, double b) {
    const Real sum = two_sum(a.hi, b);
    return two_sum(sum.hi, sum.lo + a.lo);
}

inline Real operator+(double a, Real b) { return b + a; }
inline Real operator-(Real a) { return {-a.hi, -a.lo}; }
inline Real operator-(Real a, Real b) { return a + (-b); }
inline Real operator-(Real a, double b) { return a + (-b); }
inline Real operator-(double a, Real b) { return -b + a; }

inline Real operator*(Real a, Real b) {
    const double product = a.hi * b.hi;
    const double error = std::fma(a.hi, b.hi, -product) + a.hi * b.lo + a.lo * b.hi;
    return two_sum(product, error);
}

inline Real operator*(Real a, double b) {
    const double product = a.hi * b;
    if (b == 0.5 || b == 2.0 || b == -1.0) return {product, a.lo * b};
    return two_sum(product, std::fma(a.hi, b, -product) + a.lo * b);
}

inline Real operator*(double a, Real b) { return b * a; }

inline Real operator/(Real a, Real b) {
    const double high = a.hi / b.hi;
    const Real remainder = a - b * high;
    const double low = remainder.hi / b.hi;
    return two_sum(high, low) + (remainder - b * low).hi / b.hi;
}

inline Real& operator+=(Real& a, Real b) { return a = a + b; }

inline bool operator==(Real a, Real b) { return a.hi == b.hi && a.lo == b.lo; }
inline bool operator!=(Real a, Real b) { return !(a == b); }
inline bool operator<(Real a, Real b) {
    return a.hi < b.hi || (a.hi == b.hi && a.lo < b.lo);
}
inline bool operator>(Real a, Real b) { return b < a; }

inline Real abs(Real x) { return x < 0 ? -x : x; }

inline Real scale_by_power_of_two(Real x, int exponent) {
    return {std::ldexp(x.hi, exponent), std::ldexp(x.lo, exponent)};
}

inline Real sqrt(Real x) {
    if (x == 0) return x;
    const double root = std::sqrt(x.hi);
    return two_sum(root, (x - Real(root) * root).hi / (2.0 * root));
}

inline constexpr Real pi{3.1415926535897931, 1.2246467991473532e-16};
inline constexpr Real ln2{0.69314718055994529, 2.3190468138462996e-17};

inline const auto reciprocals = [] {
    std::array<Real, 42> result{};
    for (std::size_t i = 1; i < result.size(); ++i)
        result[i] = Real(1) / static_cast<double>(i);
    return result;
}();

inline const auto inverse_factorials = [] {
    std::array<Real, 30> result{};
    result[0] = 1;
    for (std::size_t i = 1; i < result.size(); ++i)
        result[i] = result[i - 1] * reciprocals[i];
    return result;
}();

inline Real log(Real x) {
    if (!(x > 0)) return std::numeric_limits<double>::quiet_NaN();
    int exponent;
    const double high = std::frexp(x.hi, &exponent);
    Real mantissa{high, std::ldexp(x.lo, -exponent)};
    if (high < 0.70710678118654757) {
        mantissa = 2 * mantissa;
        --exponent;
    }
    const Real ratio = (mantissa - 1) / (mantissa + 1);
    const Real square = ratio * ratio;
    Real series = reciprocals[41];
    for (int i = 39; i >= 1; i -= 2) series = reciprocals[i] + square * series;
    return exponent * ln2 + (2 * ratio) * series;
}

inline std::pair<Real, Real> sincos(Real angle) {
    const int quadrant = static_cast<int>(std::round(angle.hi / (0.5 * pi.hi)));
    const Real x = angle - pi * (0.5 * quadrant);
    const Real minus_square = -x * x;
    const double magnitude = std::abs(x.hi);
    const int terms = magnitude < 0.01 ? 6 : (magnitude < 0.125 ? 9 : 14);
    Real sine = inverse_factorials[2 * terms + 1];
    Real cosine = inverse_factorials[2 * terms];
    for (int i = terms - 1; i >= 0; --i) {
        sine = inverse_factorials[2 * i + 1] + minus_square * sine;
        cosine = inverse_factorials[2 * i] + minus_square * cosine;
    }
    sine = x * sine;
    switch ((quadrant + 4) % 4) {
        case 0: return {sine, cosine};
        case 1: return {cosine, -sine};
        case 2: return {-sine, -cosine};
        default: return {-cosine, sine};
    }
}

inline Real asinh(Real x) {
    const Real a = abs(x);
    if (a < 1e-11) return x - (x * x * x) * reciprocals[6];
    const Real value = a > 1e100 ? log(a) + ln2 : log(a + sqrt(1 + a * a));
    return x < 0 ? -value : value;
}

inline std::pair<Real, Real> sinhcosh(Real x) {
    const int exponent = static_cast<int>(std::round(x.hi / ln2.hi));
    const Real remainder = x - exponent * ln2;
    Real series = inverse_factorials[24];
    for (int i = 23; i >= 1; --i) series = inverse_factorials[i] + remainder * series;
    const Real increment = remainder * series;
    if (exponent == 0) {
        const Real half_ratio = (0.5 * increment) / (1 + increment);
        return {half_ratio * (2 + increment), 1 + half_ratio * increment};
    }
    const Real exp = scale_by_power_of_two(1 + increment, exponent);
    const Real inverse = 1 / exp;
    return {(exp - inverse) * 0.5, (exp + inverse) * 0.5};
}

} // namespace Tesseroid::detail::near_field

#if defined(_MSC_VER)
#pragma float_control(pop)
#endif

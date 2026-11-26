#pragma once

#include <ginac/ginac.h>

#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

namespace hypra {
namespace detail {

// Multiply a truncated power series by (1 + slope*t), in place.
inline void multiply_linear(std::vector<GiNaC::numeric>& series, const GiNaC::numeric& slope)
{
    for (std::size_t k = series.size() - 1; k > 0; --k)
        series[k] += slope * series[k - 1];
}

// Choosing distinct factors from the product over 1 <= k < n gives strict
// descending indices. Each chosen power appends one compressed HPL index.
inline void sum_inner_words(const GiNaC::symbol& z, const std::vector<GiNaC::numeric>& inner,
                            int degree, GiNaC::lst& word, const GiNaC::numeric& weight,
                            std::vector<GiNaC::ex>& coefficients)
{
    coefficients[degree] += weight * (word.nops() ? GiNaC::H(word, z) : GiNaC::ex(1));
    for (int index = 1; degree + index < static_cast<int>(coefficients.size()); ++index) {
        if (!inner[index].is_zero()) {
            word.append(index);
            sum_inner_words(z, inner, degree + index, word, weight * inner[index], coefficients);
            word.remove_last();
        }
    }
}

} // namespace detail

// Return the epsilon polynomial through the inclusive degree 'through' for a
// single pF(p-1) in |z| < 1. An upper pair is (base, slope), and each lower
// parameter is 1 + slope*eps. Supply distinct GiNaC symbols for z and eps.
inline GiNaC::ex canonical_pfq(const std::vector<std::pair<int, GiNaC::numeric>>& upper,
                               const std::vector<GiNaC::numeric>& lower_slopes,
                               const GiNaC::symbol& z, const GiNaC::symbol& eps, int through)
{
    if (upper.empty() || upper.size() - 1 != lower_slopes.size())
        throw std::invalid_argument("expected p upper and p-1 lower parameters");
    if (through < 0 || through > 12)
        throw std::invalid_argument("inclusive epsilon degree must be between 0 and 12");
    if (z.is_equal(eps))
        throw std::invalid_argument("z and epsilon must be distinct symbols");

    std::size_t zeros = 0;
    GiNaC::numeric amplitude = 1;
    for (const auto& [base, slope] : upper) {
        if ((base != 0 && base != 1) || !slope.is_rational())
            throw std::invalid_argument("upper parameters require base 0 or 1 and rational slope");
        if (base == 0) {
            ++zeros;
            amplitude *= slope;
        }
    }
    for (const auto& slope : lower_slopes) {
        if (!slope.is_rational())
            throw std::invalid_argument("lower slopes must be exact rational numbers");
    }
    if (amplitude.is_zero() || zeros > static_cast<std::size_t>(through))
        return 1;
    const int leading = static_cast<int>(zeros);

    // In the nth hypergeometric term (n >= 1), factor out
    // amplitude * (eps/n)^leading. The remaining factor at n is outer(eps/n).
    // At each k < n there is an inner(eps/k), also including base-zero uppers.
    std::vector<GiNaC::numeric> outer(through - leading + 1);
    outer[0] = 1;
    for (const auto& [base, slope] : upper) {
        if (base == 1)
            detail::multiply_linear(outer, slope);
    }
    for (const auto& slope : lower_slopes) {
        for (std::size_t k = 1; k < outer.size(); ++k)
            outer[k] -= slope * outer[k - 1]; // Divide by (1 + slope*t).
    }
    auto inner = outer;
    for (const auto& [base, slope] : upper) {
        if (base == 0)
            detail::multiply_linear(inner, slope);
    }

    std::vector<GiNaC::ex> coefficients(through + 1);
    if (leading == 0) {
        // No 1/n power in the constant outer term. Sum its geometric tail first.
        GiNaC::lst empty;
        detail::sum_inner_words(z, inner, 0, empty, 1, coefficients);
        for (auto& coefficient : coefficients)
            coefficient *= z / (1 - z);
    }
    for (int degree = leading == 0 ? 1 : leading; degree <= through; ++degree) {
        const auto weight = amplitude * outer[degree - leading];
        if (weight.is_zero())
            continue;
        GiNaC::lst word;
        word.append(degree);
        detail::sum_inner_words(z, inner, degree, word, weight, coefficients);
    }
    coefficients[0] = (1 + coefficients[0]).normal(); // Include n = 0.
    GiNaC::ex polynomial = 0;
    for (int k = 0; k <= through; ++k)
        polynomial += coefficients[k] * GiNaC::pow(eps, k);
    return polynomial.collect(eps);
}

} // namespace hypra

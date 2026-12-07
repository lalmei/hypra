#pragma once

#include <hypra/ginac.hpp>

namespace hypra {
namespace detail {

// Match the total shift budget of the Python contiguous planner. The matched
// Gauss formula advances its upper/lower pair together, by m steps from (0,1).
inline constexpr int max_integer_shifts = 24;

inline GiNaC::ex matched_gauss_series(int m, const GiNaC::ex& slope, const GiNaC::symbol& z,
                                      const GiNaC::symbol& eps, int through)
{
    // (b)_n/(b+1)_n = b/(b+n), where b = m + slope*eps. Reindexing j=n+m
    // leaves the tail of Li_{k+1}(z) at each order in 1/(j+slope*eps).
    GiNaC::ex polynomial = 0, previous = 0, slope_power = 1;
    const int order = slope.is_zero() ? 0 : through;
    for (int k = 0; k <= order; ++k) {
        GiNaC::ex tail = k == 0 ? -GiNaC::log(1 - z) : GiNaC::Li(k + 1, z);
        for (int j = 1; j < m; ++j)
            tail -= GiNaC::pow(z, j) / GiNaC::pow(GiNaC::numeric(j), k + 1);
        const GiNaC::ex current = slope_power * tail;
        polynomial += (m * current + slope * previous) * GiNaC::pow(eps, k);
        previous = current;
        slope_power *= -slope;
    }
    return (polynomial / GiNaC::pow(z, m)).collect(eps);
}

} // namespace detail

// Expand one pF(p-1) on its |z| < 1 power-series branch, through the inclusive
// epsilon degree (0..12). Each (base, slope) denotes base + slope*eps.
// Supports nonnegative integer uppers with base-one lowers, and both upper
// permutations of 2F1(1,b;b+1;z) with b=m+s*eps, 1 <= m <= 24. The latter
// expression contains z^(-m); at z=0 its finite limit is exactly 1.
inline GiNaC::ex shifted_pfq(const std::vector<affine_parameter>& upper,
                             const std::vector<affine_parameter>& lower,
                             const GiNaC::symbol& z, const GiNaC::symbol& eps, int through)
{
    detail::check_expansion(upper.size(), lower.size(), z, eps, through);
    for (const auto& [base, slope] : upper) {
        if (!base.is_nonneg_integer())
            throw std::invalid_argument("shifted_pfq requires exact nonnegative integer upper bases");
        detail::check_slope(slope, z, eps);
    }
    for (const auto& [base, slope] : lower) {
        if (!base.is_pos_integer())
            throw std::invalid_argument("shifted_pfq requires exact positive integer lower bases");
        detail::check_slope(slope, z, eps);
    }

    if (lower.size() == 1 && lower.front().first > 1) {
        for (std::size_t i = 0; i < upper.size(); ++i) {
            const auto& [m, slope] = upper[i];
            const auto& [other_base, other_slope] = upper[1 - i];
            if (m + 1 == lower.front().first && other_base == 1 && other_slope.expand().is_zero()
                && (lower.front().second - slope).expand().is_zero()) {
                if (m > detail::max_integer_shifts)
                    throw std::invalid_argument("matched Gauss base m exceeds the 24-shift budget");
                return detail::matched_gauss_series(m.to_int(), slope, z, eps, through);
            }
        }
    }

    std::vector<GiNaC::ex> lower_slopes;
    for (const auto& [base, slope] : lower) {
        if (base != 1)
            throw std::invalid_argument("use base-one lowers or the matched Gauss family 2F1(1,b;b+1;z)");
        lower_slopes.push_back(slope);
    }
    auto canonical_upper = upper;
    int shifts = 0;
    for (auto& parameter : canonical_upper) {
        auto& base = parameter.first;
        if (base > 1) {
            if (base - 1 > detail::max_integer_shifts - shifts)
                throw std::invalid_argument("total positive upper shifts exceed the budget of 24");
            shifts += base.to_int() - 1;
            base = 1;
        }
    }
    const auto initial = canonical_pfq(canonical_upper, lower_slopes, z, eps, through);
    if (shifts == 0 || initial.is_equal(1))
        return initial;

    std::vector<GiNaC::ex> coefficients;
    for (int k = 0; k <= through; ++k)
        coefficients.push_back(initial.coeff(eps, k));
    for (const auto& [base, slope] : upper) {
        const int target = base.to_int();
        for (int j = 1; j < target; ++j) {
            // F(a+1) = F(a) + D, with (j + slope*eps)D = z*dF(a)/dz.
            // Normalize each coefficient before another shift differentiates it.
            GiNaC::ex delta = 0;
            for (auto& coefficient : coefficients) {
                delta = (z * coefficient.diff(z) - slope * delta) / j;
                coefficient = (coefficient + delta).normal();
            }
        }
    }
    GiNaC::ex polynomial = 0;
    for (int k = 0; k <= through; ++k)
        polynomial += coefficients[k] * GiNaC::pow(eps, k);
    return polynomial.collect(eps);
}

} // namespace hypra

#include <hypra/ginac.hpp>
#include <hypra/shifted_pfq.hpp>

#include <iostream>

namespace {
using namespace GiNaC;

ex taylor(const ex& value, const symbol& variable, int degree)
{
    return series_to_poly(value.series(variable == 0, degree + 1)).expand();
}

// GiNaC can leave generic H nodes unevaluated in a Taylor expansion.
// For a positive compact index m, [z^n] H(m, tail; z) is the sum of
// [z^j] H(tail; z) for 0 <= j < n, divided by n^m.
ex z_series(const ex& value, const symbol& z, int degree)
{
    exset nodes;
    value.find(H(wild(0), z).hold(), nodes);
    exmap replacements;
    for (const auto& node : nodes) {
        const ex indices = node.op(0);
        std::vector<ex> suffix(degree + 1);
        suffix[0] = 1;
        for (std::size_t i = indices.nops(); i > 0; --i) {
            const ex index = indices.op(i - 1);
            if (!index.info(info_flags::posint))
                throw std::runtime_error("expected a positive multiple-polylogarithm index");
            ex partial_sum = 0;
            std::vector<ex> next(degree + 1);
            for (int n = 1; n <= degree; ++n) {
                partial_sum += suffix[n - 1];
                next[n] = partial_sum / pow(n, index);
            }
            suffix = std::move(next);
        }
        ex polynomial = 0;
        for (int n = 1; n <= degree; ++n)
            polynomial += suffix[n] * pow(z, n);
        replacements[node] = polynomial;
    }
    return taylor(value.subs(replacements, subs_options::no_pattern), z, degree);
}

using parameters = std::vector<hypra::affine_parameter>;

void check_pochhammer_series(const char* name, const ex& result, const parameters& upper,
                             const parameters& lower, const symbol& z, const symbol& eps, int order)
{
    constexpr int degree = 7;
    const ex actual = result.expand();
    if (!actual.is_polynomial(eps) || actual.degree(eps) > order)
        throw std::runtime_error("result exceeds requested epsilon order");

    // The n=0 term also checks that an apparent pole at z=0 is removable.
    ex expected = 1, term = 1;
    for (int n = 1; n <= degree; ++n) {
        for (const auto& [base, slope] : upper)
            term *= n - 1 + base + slope * eps;
        for (const auto& [base, slope] : lower)
            term /= n - 1 + base + slope * eps;
        term = taylor(term / n, eps, order);
        expected += term * pow(z, n);
    }
    expected = expected.expand();
    for (int k = 0; k <= order; ++k) {
        const ex error = z_series(actual.coeff(eps, k), z, degree) - expected.coeff(eps, k);
        if (!error.normal().is_zero()) {
            std::cerr << name << " disagrees at epsilon^" << k << " by " << error << '\n';
            throw std::runtime_error("exact coefficient comparison failed");
        }
    }
}

template<class Base = int, class Slope = numeric, class LowerSlope = numeric>
void compare(const char* name, const std::vector<std::pair<Base, Slope>>& upper,
             const std::vector<LowerSlope>& lower, int order)
{
    symbol z("z"), eps("eps");
    parameters lower_parameters;
    for (const auto& slope : lower)
        lower_parameters.emplace_back(1, slope);
    const ex result = hypra::canonical_pfq(upper, lower, z, eps, order);
    check_pochhammer_series(name, result, parameters(upper.begin(), upper.end()), lower_parameters,
                            z, eps, order);
}

void check_shifted_families()
{
    using hypra::shifted_pfq;
    symbol a("a"), b("b"), z("z"), eps("eps");
    auto check = [&](const char* name, const parameters& upper, const parameters& lower, int order) {
        const ex result = shifted_pfq(upper, lower, z, eps, order);
        check_pochhammer_series(name, result, upper, lower, z, eps, order);
        return result;
    };
    const ex canonical = check("canonical parameters via shifted API", {{1, 0}, {0, -1}},
                               {{1, -2}}, 3);
    const ex original = hypra::canonical_pfq({{1, 0}, {0, -1}}, {-2}, z, eps, 3);
    if (!(canonical - original).normal().is_zero())
        throw std::runtime_error("canonical and shifted entry points disagree");

    check("two shifted upper parameters", {{2, a}, {0, b}, {3, numeric(1, 2)}},
          {{1, 1}, {1, -1}}, 3);
    check("fixed zero with a shifted upper", {{3, a}, {0, 0}}, {{1, 0}}, 3);
    check("order-zero binomial at the shift limit", {{25, 2}}, {}, 0);
    check("zero-slope Gauss at the shift limit", {{1, 0}, {24, 0}}, {{25, 0}}, 2);

    const ex slope = pow(a + 1, 2);
    const parameters gauss_lower{{4, slope.expand()}};
    const ex gauss = check("symbolic shifted Gauss", {{3, slope}, {1, 0}}, gauss_lower, 3);
    const ex permuted = shifted_pfq({{1, 0}, {3, slope}}, gauss_lower, z, eps, 3);
    if (!(gauss - permuted).normal().is_zero())
        throw std::runtime_error("permuting Gauss upper parameters changed the result");

    // For 2F1(1,1-eps;2-eps;z) the defining nth coefficient is (1-eps)/(n+1-eps).
    const ex benchmark = check("NNLO shifted Gauss", {{1, 0}, {1, -1}}, {{2, -1}}, 2);
    const std::vector<ex> expected{-log(1 - z), Li(2, z) + log(1 - z), Li(3, z) - Li(2, z)};
    for (int k = 0; k <= 2; ++k) {
        if (!(z * benchmark.coeff(eps, k) - expected[k]).normal().is_zero())
            throw std::runtime_error("NNLO shifted Gauss coefficient disagrees");
    }
}

void check_symbolic_slopes()
{
    symbol a("a"), b("b"), c("c"), z("z"), eps("eps");
    const ex slope = a + a * b / 2;
    const std::vector<hypra::affine_parameter> upper{{1, slope}, {0, b}};
    const std::vector<ex> lower{c};
    constexpr int order = 3;
    compare("symbolic polynomial slopes", upper, lower, order);

    const ex result = hypra::canonical_pfq(upper, lower, z, eps, order);
    if (!(result.subs(b == 0) - 1).normal().is_zero())
        throw std::runtime_error("specializing the moving upper parameter to zero must give one");

    // Setting c to the first upper slope cancels that parameter against the lower.
    const ex binomial = result.subs(c == slope);
    for (int k = 0; k <= order; ++k) {
        const ex expected = pow(-b * log(1 - z), k) / factorial(k);
        if (!(binomial.coeff(eps, k) - expected).normal().is_zero())
            throw std::runtime_error("coincident symbolic parameters must give the binomial series");
    }
}

void check_binomial_coefficients()
{
    symbol z("z"), eps("eps");
    const numeric slope(-3, 4);
    constexpr int order = 12;
    const ex actual = hypra::canonical_pfq({{1, slope}}, {}, z, eps, order);
    if (!actual.is_polynomial(eps) || actual.degree(eps) > order)
        throw std::runtime_error("binomial result exceeds requested epsilon order");

    // 1F0(1 + slope*eps;;z) = exp(-slope*eps*log(1-z)) / (1-z).
    for (int k = 0; k <= order; ++k) {
        const ex expected = pow(-slope * log(1 - z), k) / (factorial(k) * (1 - z));
        if (!(actual.coeff(eps, k) - expected).normal().is_zero()) {
            std::cerr << "binomial disagrees at epsilon^" << k << '\n';
            throw std::runtime_error("exact binomial coefficient comparison failed");
        }
    }
}

template<class F>
void expect_invalid(F test)
{
    try {
        test();
    } catch (const std::invalid_argument&) {
        return;
    }
    throw std::runtime_error("expected invalid_argument");
}

void check_shifted_rejections()
{
    using hypra::shifted_pfq;
    symbol a("a"), z("z"), eps("eps");
    expect_invalid([&] { shifted_pfq({{1, 0}, {3, a}}, {{4, a + 1}}, z, eps, 2); });
    expect_invalid([&] { shifted_pfq({{3, a}, {1, 1}}, {{4, a}}, z, eps, 2); });
    expect_invalid([&] { shifted_pfq({{1, 0}, {3, a}}, {{5, a}}, z, eps, 2); });
    expect_invalid([&] { shifted_pfq({{numeric(3, 2), 1}}, {}, z, eps, 2); });
    expect_invalid([&] { shifted_pfq({{1, 0}, {2, 1}}, {{numeric(3, 2), 1}}, z, eps, 2); });
    expect_invalid([&] { shifted_pfq({{1, 0}, {2, eps}}, {{3, eps}}, z, eps, 2); });
    expect_invalid([&] { shifted_pfq({{-1, a}}, {}, z, eps, 2); });
    expect_invalid([&] { shifted_pfq({{13, 0}, {14, 0}}, {{1, 1}}, z, eps, 2); });
    expect_invalid([&] { shifted_pfq({{1, 0}, {25, a}}, {{26, a}}, z, eps, 2); });
}
} // namespace

int main()
{
    using namespace GiNaC;
    using hypra::canonical_pfq;
    const std::vector<std::pair<int, numeric>> upper{{1, 0}, {0, -1}};
    const std::vector<numeric> lower{-2};
    compare("README 2F1 with legacy numeric containers", upper, lower, 5);
    compare("all base one", {{1, 2}, {1, -1}, {1, numeric(2, 3)}}, {numeric(-1, 2), 1}, 4);
    compare("multiple zero bases", {{0, -1}, {1, 3}, {0, numeric(2, 3)}}, {1, -2}, 5);
    compare("fixed zero upper", {{0, 0}, {1, 3}}, {-1}, 5);
    compare("first moving term beyond order", {{0, 1}, {0, -1}}, {1}, 1);
    compare("geometric constant", {{1, 0}}, {}, 0);
    check_binomial_coefficients();
    check_symbolic_slopes();
    check_shifted_families();
    check_shifted_rejections();

    symbol a("a"), z("z"), eps("eps");
    expect_invalid([&] { canonical_pfq({}, {}, z, eps, 2); });
    expect_invalid([&] { canonical_pfq({{1, 0}}, {1}, z, eps, 2); });
    expect_invalid([&] { canonical_pfq({{2, 1}}, {}, z, eps, 2); });
    expect_invalid([&] { canonical_pfq({{numeric(1, 2), 0}}, {}, z, eps, 2); });
    expect_invalid([&] { canonical_pfq({{0.5, 0}}, {}, z, eps, 2); });
    expect_invalid([&] { canonical_pfq({{1, a + eps}}, {}, z, eps, 2); });
    expect_invalid([&] { canonical_pfq({{1, 0}, {0, a}}, {a + z}, z, eps, 2); });
    expect_invalid([&] { canonical_pfq({{1, sin(a)}}, {}, z, eps, 2); });
    expect_invalid([&] { canonical_pfq({{1, a}, {1, 0}}, {1 / (1 + a)}, z, eps, 2); });
    expect_invalid([&] { canonical_pfq({{1, numeric(0.5)}}, {}, z, eps, 2); });
    expect_invalid([&] { canonical_pfq({{0, 0}, {1, numeric(0.5) * a}}, {0}, z, eps, 2); });
    expect_invalid([&] { canonical_pfq({{0, 0}, {0, 0}}, {numeric(0.5)}, z, eps, 0); });
    expect_invalid([&] { canonical_pfq({{1, 0}}, {}, z, eps, -1); });
    expect_invalid([&] { canonical_pfq({{1, 0}}, {}, z, eps, 13); });
    expect_invalid([&] { canonical_pfq({{1, 0}}, {}, z, z, 2); });
}

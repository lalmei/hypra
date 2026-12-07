#include <hypra/ginac.hpp>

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

template<class Base = int, class Slope = numeric, class LowerSlope = numeric>
void compare(const char* name, const std::vector<std::pair<Base, Slope>>& upper,
             const std::vector<LowerSlope>& lower, int order)
{
    symbol z("z"), eps("eps");
    constexpr int degree = 7;
    const ex actual = hypra::canonical_pfq(upper, lower, z, eps, order).expand();
    if (!actual.is_polynomial(eps) || actual.degree(eps) > order)
        throw std::runtime_error("result exceeds requested epsilon order");

    // Reference from the defining hypergeometric series, term by term.
    ex expected = 1, term = 1;
    for (int n = 1; n <= degree; ++n) {
        for (const auto& [base, slope] : upper)
            term *= n - 1 + base + slope * eps;
        for (const auto& slope : lower)
            term /= n + slope * eps;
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

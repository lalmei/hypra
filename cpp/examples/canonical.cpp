#include <hypra/ginac.hpp>
#include <iostream>

int main()
{
    GiNaC::symbol z("z"), eps("eps");
    // 2F1(1, -eps; 1 - 2*eps; z)
    auto p = hypra::canonical_pfq({{1, 0}, {0, -1}}, {-2}, z, eps, 2);
    std::cout << p.coeff(eps, 2) << '\n';
}

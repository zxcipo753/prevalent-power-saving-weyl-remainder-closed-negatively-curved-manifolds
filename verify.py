#!/usr/bin/env python3
"""Exact companion calculations. No libraries outside Python's standard library.

The checks cover finite algebra and exponent arithmetic in the paper.
They do not evaluate loop sums or establish analytic or probabilistic bounds.
"""

from collections import defaultdict
from fractions import Fraction as F
from math import factorial


def require(ok, what):
    if not ok:
        raise ArithmeticError(what)


# Sparse multivariate polynomials over Q. Variables are strings.
def polynomial(*terms):
    out = defaultdict(F)
    for coeff, names in terms:
        out[tuple(sorted(names))] += F(coeff)
    return {m: c for m, c in out.items() if c}


def constant(a):
    return polynomial((a, ()))


def var(x):
    return polynomial((1, (x,)))


def add(*args):
    return polynomial(*[(c, m) for a in args for m, c in a.items()])


def times(a, *args):
    for b in args:
        a = polynomial(*[(c * d, m + n)
                         for m, c in a.items() for n, d in b.items()])
    return a


def scale(c, *args):
    return times(constant(c), *args)


def derivative(a, name):
    terms = []
    for mon, c in a.items():
        if name in mon:
            i = mon.index(name)
            terms.append((c * mon.count(name), mon[:i] + mon[i + 1:]))
    return polynomial(*terms)


def determinant(matrix):
    if not matrix:
        return constant(1)
    return add(*(scale((-1)**i, scalar,
                       determinant([row[:i] + row[i + 1:]
                                    for row in matrix[1:]]))
                 for i, scalar in enumerate(matrix[0]) if scalar))


def check_mixed_determinant():
    # One general 2 by 2 Schur step with a symmetric pivot.
    a, b, c = (var(x) for x in "abc")
    x = [[var("X%d%d" % (i, j)) for j in range(2)] for i in range(2)]
    y = [[var("Y%d%d" % (i, j)) for j in range(2)] for i in range(2)]
    adj = [[c, scale(-1, b)], [scale(-1, b), a]]

    def product(u, v):
        return [[add(*(times(u[i][h], v[h][j]) for h in range(2)))
                 for j in range(2)] for i in range(2)]

    left = determinant(product(product(x, adj), y))
    right = times(determinant(x), determinant([[a, b], [b, c]]), determinant(y))
    require(left == right and left, "Schur determinant with cleared denominator")
    # In a flat chain of m equal steps E_i=m |x_i-x_(i-1)|^2/2,
    # dividing the scalar Hessian by m gives continuant K_n=n+1.
    n = var("n")
    require(add(scale(2, n), scale(-1, add(n, constant(-1)))) ==
            add(n, constant(1)), "flat continuant induction")


def check_riesz():
    d, ell, beta = var("d"), var("l"), var("beta")
    p = scale(F(1, 2), add(d, constant(-1)))
    beta_l = add(ell, scale(-1, p))
    # Acting on chi^beta(t^2-r^2) produces
    # [2(d+1) + 4(beta-1)] chi^(beta-1).
    radial = add(scale(2, add(d, constant(1))),
                 scale(4, add(beta_l, constant(-1))))
    require(radial == scale(4, ell), "normalization H_l / H_(l-1)")
    # The radial derivative on H_l is -2r/(4l) H_(l-1).
    # Clear l from V_l + (r/l) d_r V_l = r^beta.
    # The transport integral gives V_l = l r^beta/(l+beta).
    require(add(times(ell, ell), times(ell, beta)) ==
            times(ell, add(beta, ell)), "transport integral on monomials")
    # Verify the cross term from U0=Theta^(-1/2) using its log-derivative.
    r, th, u, v, dv = map(var, ["r", "DlogTheta", "U0", "V", "Vprime"])
    duv = add(scale(F(-1, 2), th, u, v), times(u, dv))
    radial_product = add(times(ell, u, v), times(r, duv),
                         scale(F(1, 2), r, th, u, v))
    require(radial_product == times(u, add(times(ell, v), times(r, dv))),
            "transport after division by U0")
    # H^3, curvature -1. With U0=r/sinh r and a=coth r, b=1/sinh r,
    # differentiate exactly using a'=1-a^2 and b'=-ab.
    a, b = var("a"), var("b")

    def radial_derivative(poly):
        return add(derivative(poly, "r"),
                   times(derivative(poly, "a"), add(constant(1), scale(-1, a, a))),
                   scale(-1, a, b, derivative(poly, "b")))

    base = times(r, b)
    first = radial_derivative(base)
    require(add(radial_derivative(first), scale(2, a, first), base) == {},
            "H^3 radial Laplacian of U0 equals -U0")
    # Thus U_l=(-1)^l U0, consistent with the mass shift by 1.


def check_ibp():
    # A key (l, bs) denotes the derivative pattern a^(l) prod Phi^(1+b)
    # with implicit denominator (Phi')^(Q+len(bs)). Differentiate the
    # full pattern, including the denominator after one extra division.
    patterns = {(0, ()): 1}
    for q in range(25):
        require(sum(abs(c) for c in patterns.values()) <= 3**q * factorial(q),
                "IBP coefficient bound")
        nxt = defaultdict(int)
        for (l, bs), coeff in patterns.items():
            require(l + sum(bs) == q and q + len(bs) <= 2*q,
                    "IBP derivative and denominator orders")
            if q == 24:
                continue
            nxt[l + 1, bs] += coeff
            for i in range(len(bs)):
                new = list(bs)
                new[i] += 1
                nxt[l, tuple(sorted(new))] += coeff
            nxt[l, (1,) + bs] -= (q + 1 + len(bs)) * coeff
        if q == 24:
            break
        # At Q=q+1 the extreme derivatives hit only a or only the denominator.
        require(nxt[q+1, ()] == 1, "highest amplitude derivative")
        require(nxt[0, (1,)*(q+1)] == (-1)**(q+1) *
                factorial(2*q+2) // (2**(q+1)*factorial(q+1)),
                "coefficient of the highest inverse power")
        patterns = dict(nxt)
    q, h = var("q"), var("h")
    # At most 1+h+(q+1+h) <= 3(q+1) if h<=q.
    budget = add(scale(3, add(q, constant(1))),
                 scale(-1, add(q, constant(2), scale(2, h))))
    require(budget == add(constant(1), scale(2, add(q, scale(-1, h)))),
            "coefficient growth for arbitrary q")


def check_budgets():
    alpha = F(1, 32)
    # The unspecified finite polynomial and factorial exponents are to be
    # absorbed by choosing tau small. Reserve 1/16 per order here.
    loss = F(1, 16)
    require(-1 + 2*alpha + loss <= -F(3, 4), "high transport term")
    # floor(q/2) >= q/2-1/2. For q>=4s+20, s<=q/4 and q>=20.
    slope = -F(1, 2) + 2*alpha + loss + alpha/4
    overhead = F(3, 2) + 2*alpha
    require(slope + overhead/20 < -F(1, 5), "retarded source exponent")
    beta_cap = alpha/4
    require(-1 + 2*(F(1, 8) + beta_cap) + loss < -F(1, 2),
            "exponent after averaging separated terms")
    require(-F(1, 8) + F(1, 100) < -F(1, 10), "probe jets")
    require(1 + F(1, 12) - F(4, 3) == -F(1, 4), "Markov exponent")
    min_p = F(1, 2)
    require(min_p - F(1, 3) - F(1, 16) == F(5, 48) > F(1, 100),
            "surface margin")
    require((1 + F(1, 6))/4 == F(7, 24) < F(1, 3),
            "sufficient signed integral")
    # The two implications of the signed criterion, with p = (d-1)/2.
    # Forward: the normalized square costs at most Lambda^(2p-e)
    # for e=min(epsilon,p). Undo normalization and take a square root.
    # Reverse: write delta=3*tau+gap with gap>0, then compare
    # Lambda^(-2p) * T^3 * Lambda^(4p-2delta) with Lambda^(2p-delta).
    p, e, gap, tau = map(var, ["p", "e", "gap", "tau"])
    normalized = add(scale(2, p), scale(-1, e))
    require(scale(F(1, 2), add(normalized, scale(2, p))) ==
            add(scale(2, p), scale(-F(1, 2), e)), "signed criterion forward")
    delta = add(scale(3, tau), gap)
    estimate = add(scale(-2, p), scale(3, tau), scale(4, p), scale(-2, delta))
    target = add(scale(2, p), scale(-1, delta))
    require(add(target, scale(-1, estimate)) == gap, "signed criterion reverse")
    # The number of degree <= m monomials has growth exponent d*m*xi.
    d, m = var("d"), var("m")
    # Clear 4dm in d*m*(tau/(4*d*m)) = tau/4.
    require(times(d, m, tau) == scale(F(1, 4), scale(4, d, m), tau),
            "Taylor record exponent")
    for dimension in range(2, 17):
        for degree in range(1, 33):
            ratio = F(1, 4*dimension*degree)
            require(dimension*degree*ratio == F(1, 4) < 1, "record growth")
    require(F(4) - F(1, 2) > 3, "Taylor accuracy with polynomial loss")


def check_cancellation():
    # Two coherent families of positive masses x,y and phases 0,pi.
    # Compare the signed fourth power with its unsigned counterpart.
    x, y = var("x"), var("y")
    diff, total = add(x, scale(-1, y)), add(x, y)

    def fourth(poly):
        return times(poly, poly, poly, poly)

    require(add(fourth(total), scale(-1, fourth(diff))) ==
            scale(8, x, y, add(times(x, x), times(y, y))),
            "cross-family cancellation")
    require(fourth(add(x, scale(-1, x))) == {} and
            fourth(add(x, x)) == scale(16, fourth(x)), "coherent family check")


def main():
    groups = [check_mixed_determinant, check_riesz, check_ibp,
              check_budgets, check_cancellation]
    for check in groups:
        check()
        print("PASS", check.__name__)
    print("Exact companion checks only. Prescribed-metric power saving remains unproved.")


if __name__ == "__main__":
    main()


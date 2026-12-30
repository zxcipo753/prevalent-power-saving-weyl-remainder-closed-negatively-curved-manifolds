#!/usr/bin/env python3
"""Exact companion calculations for the sharp Weyl remainder (Python 3.8+).

The checks cover finite algebra and exponent arithmetic in the paper.
They do not evaluate loop sums or establish analytic or probabilistic bounds.
"""

from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import factorial

checks = 0


def require(ok, what):
    global checks
    if not ok:
        raise ArithmeticError(what)
    checks += 1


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
        a = polynomial(*[(c * d, m + n) for m, c in a.items() for n, d in b.items()])
    return a


def scale(c, *args):
    return times(constant(c), *args)


def derivative(a, name):
    terms = []
    for mon, c in a.items():
        if name in mon:
            i = mon.index(name)
            terms.append((c * mon.count(name), mon[:i] + mon[i + 1 :]))
    return polynomial(*terms)


def determinant(matrix):
    if not matrix:
        return constant(1)
    return add(
        *(
            scale(
                (-1) ** i,
                scalar,
                determinant([row[:i] + row[i + 1 :] for row in matrix[1:]]),
            )
            for i, scalar in enumerate(matrix[0])
            if scalar
        )
    )


def check_mixed_determinant():
    # One general 2 by 2 Schur step with a symmetric pivot.
    a, b, c = (var(x) for x in "abc")
    x = [[var(f"X{i}{j}") for j in range(2)] for i in range(2)]
    y = [[var(f"Y{i}{j}") for j in range(2)] for i in range(2)]
    adj = [[c, scale(-1, b)], [scale(-1, b), a]]

    def multiply2(u, v):
        return [
            [add(*(times(u[i][h], v[h][j]) for h in range(2))) for j in range(2)]
            for i in range(2)
        ]

    left = determinant(multiply2(multiply2(x, adj), y))
    right = times(determinant(x), determinant([[a, b], [b, c]]), determinant(y))
    require(left == right and left, "Schur determinant with cleared denominator")
    # In a flat chain of m equal steps E_i=m |x_i-x_(i-1)|^2/2,
    # dividing the scalar Hessian by m gives continuant K_n=n+1.
    n = var("n")
    require(
        add(scale(2, n), scale(-1, add(n, constant(-1)))) == add(n, constant(1)),
        "flat continuant induction",
    )


def check_riesz():
    d, ell, beta = var("d"), var("l"), var("beta")
    p = scale(F(1, 2), add(d, constant(-1)))
    beta_l = add(ell, scale(-1, p))
    # Acting on chi^beta(t^2-r^2) produces
    # [2(d+1) + 4(beta-1)] chi^(beta-1).
    radial = add(scale(2, add(d, constant(1))), scale(4, add(beta_l, constant(-1))))
    require(radial == scale(4, ell), "normalization H_l / H_(l-1)")
    # The radial derivative on H_l is -2r/(4l) H_(l-1).
    # Clear l from V_l + (r/l) d_r V_l = r^beta.
    # The transport integral gives V_l = l r^beta/(l+beta).
    require(
        add(times(ell, ell), times(ell, beta)) == times(ell, add(beta, ell)),
        "transport integral on monomials",
    )
    # Verify the cross term from U0=Theta^(-1/2) using its log-derivative.
    r, th, u, v, dv = map(var, ["r", "DlogTheta", "U0", "V", "Vprime"])
    duv = add(scale(F(-1, 2), th, u, v), times(u, dv))
    radial_product = add(times(ell, u, v), times(r, duv), scale(F(1, 2), r, th, u, v))
    require(
        radial_product == times(u, add(times(ell, v), times(r, dv))),
        "transport after division by U0",
    )
    # H^3, curvature -1. With U0=r/sinh r and a=coth r, b=1/sinh r,
    # differentiate exactly using a'=1-a^2 and b'=-ab.
    a, b = var("a"), var("b")

    def radial_derivative(poly):
        return add(
            derivative(poly, "r"),
            times(derivative(poly, "a"), add(constant(1), scale(-1, a, a))),
            scale(-1, a, b, derivative(poly, "b")),
        )

    base = times(r, b)
    first = radial_derivative(base)
    require(
        add(radial_derivative(first), scale(2, a, first), base) == {},
        "H^3 radial Laplacian of U0 equals -U0",
    )
    # Thus U_l=(-1)^l U0, consistent with the mass shift by 1.


def check_ibp():
    # A key (l, bs) denotes the derivative pattern a^(l) prod Phi^(1+b)
    # with implicit denominator (Phi')^(Q+len(bs)). Differentiate the
    # full pattern, including the denominator after one extra division.
    patterns = {(0, ()): 1}
    for q in range(25):
        require(
            sum(abs(c) for c in patterns.values()) <= 3**q * factorial(q),
            "IBP coefficient bound",
        )
        require(factorial(2 * q) <= 4**q * factorial(q) ** 2, "factorial product")
        nxt = defaultdict(int)
        for (l, bs), coeff in patterns.items():
            require(
                l + sum(bs) == q and q + len(bs) <= 2 * q,
                "IBP derivative and denominator orders",
            )
            h = len(bs)
            require(
                all(j >= 1 for j in bs) and l + sum(1 + j for j in bs) <= 2 * q,
                "total numerator derivative order",
            )
            require(1 + h + q + 1 + h <= 3 * (q + 1), "one-step coefficient growth")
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
        require(nxt[q + 1, ()] == 1, "highest amplitude derivative")
        require(
            nxt[0, (1,) * (q + 1)]
            == (-1) ** (q + 1)
            * factorial(2 * q + 2)
            // (2 ** (q + 1) * factorial(q + 1)),
            "coefficient of the highest inverse power",
        )
        patterns = dict(nxt)
    q, h = var("q"), var("h")
    # At most 1+h+(q+1+h) <= 3(q+1) if h<=q.
    budget = add(
        scale(3, add(q, constant(1))), scale(-1, add(q, constant(2), scale(2, h)))
    )
    require(
        budget == add(constant(1), scale(2, add(q, scale(-1, h)))),
        "coefficient growth for arbitrary q",
    )


def check_budgets():
    alpha = F(1, 32)
    # The unspecified finite polynomial and factorial exponents are to be
    # absorbed by choosing tau small. Reserve 1/16 per order here.
    loss = F(1, 16)
    require(-1 + 2 * alpha + loss <= -F(3, 4), "high transport term")
    # floor(q/2) >= q/2-1/2. For q>=4s+20, s<=q/4 and q>=20.
    slope = -F(1, 2) + 2 * alpha + loss + alpha / 4
    overhead = F(3, 2) + 2 * alpha
    require(slope + overhead / 20 < -F(1, 5), "retarded source exponent")
    beta_cap = alpha / 4
    require(
        -1 + 2 * (F(1, 8) + beta_cap) + loss < -F(1, 2),
        "exponent after averaging separated terms",
    )
    require(-F(1, 8) + F(1, 100) < -F(1, 10), "probe jets")
    min_p = F(1, 2)
    require(min_p - F(1, 3) - F(1, 16) == F(5, 48) > F(3, 200), "surface margin")
    require((1 + F(1, 6)) / 4 == F(7, 24) < F(1, 3), "sufficient signed integral")
    # The two implications of the signed criterion, with p = (d-1)/2.
    # Forward: the normalized square costs at most Lambda^(2p-e)
    # for e=min(epsilon,p). Undo normalization and take a square root.
    # Reverse: Plancherel gives T, hence T^2 after squaring.
    p, e, gap, tau = map(var, ["p", "e", "gap", "tau"])
    normalized = add(scale(2, p), scale(-1, e))
    require(
        scale(F(1, 2), add(normalized, scale(2, p)))
        == add(scale(2, p), scale(-F(1, 2), e)),
        "signed criterion forward",
    )
    delta = add(tau, gap)
    estimate = add(scale(-2, p), scale(2, tau), scale(4, p), scale(-2, delta))
    require(estimate == add(scale(2, p), scale(-2, gap)), "signed criterion reverse")
    # P is the net exponent and a_* = 2(P+3).
    size = var("P")
    moment = scale(2, add(size, constant(3)))
    net = add(size, constant(F(1, 12)), scale(F(-2, 3), moment))
    require(net == add(scale(F(-1, 3), size), constant(F(-47, 12))), "net exponent")
    # The scaled elliptic operator on the product inserts 2-2v^2/u^2.
    u, v = var("u"), var("v")
    require(
        add(scale(2, u, u), scale(-2, v, v))
        == scale(2, add(u, scale(-1, v)), add(u, v)),
        "scaled spectral multiplier",
    )
    # The number of degree <= m monomials has growth exponent d*m*xi.
    d, m = var("d"), var("m")
    # Clear 4dm in d*m*(tau/(4*d*m)) = tau/4.
    require(
        times(d, m, tau) == scale(F(1, 4), scale(4, d, m), tau),
        "Taylor record exponent",
    )
    for dimension in range(2, 17):
        for degree in range(1, 33):
            ratio = F(1, 4 * dimension * degree)
            require(dimension * degree * ratio == F(1, 4) < 1, "record growth")
    require(F(4) - F(1, 2) > 3, "Taylor accuracy with polynomial loss")


def check_cancellation():
    # Two coherent families of positive masses x,y and phases 0,pi.
    # Compare the signed fourth power with its unsigned counterpart.
    x, y = var("x"), var("y")
    diff, total = add(x, scale(-1, y)), add(x, y)

    def fourth(poly):
        return times(poly, poly, poly, poly)

    require(
        add(fourth(total), scale(-1, fourth(diff)))
        == scale(8, x, y, add(times(x, x), times(y, y))),
        "cross-family cancellation",
    )
    require(
        fourth(add(x, scale(-1, x))) == {}
        and fourth(add(x, x)) == scale(16, fourth(x)),
        "coherent family check",
    )


def expansion_and_exponents():
    def test(ok):
        require(ok, "expansion, incidence, and band exponents")

    length = F(1, 256)  # L/J
    rate = F(1, 10**7)
    test(3 * length + F(1, 8) < F(1, 3))
    test(27 * length + 3 * rate < F(1, 8))
    test(F(1, 3) + rate < F(1, 2))
    test(60 * rate < length / 288)
    # Open exponent interval for the same law.  Neither endpoint is
    # inferred by checking a limiting ratio.
    cap = length / (9 * 60 * 288)
    test(cap == F(1, 39813120) > F(1, 10**8))
    test(27 * length + 3 * 9 * cap < F(1, 8))
    test(F(1, 3) + 9 * cap < F(1, 2))
    test(600 + 60 * (2 * 100) == 12600 < 20000)
    test(44 + 2 * 9 <= 100)
    test(12 * 3 * 4 == 144)
    # Bound the number of entries coefficient by coefficient for arbitrary
    # list capacity a, and repeat counts n and m, in the matching record.
    a, n, m = map(var, ["a", "n", "m"])
    hits = add(scale(3, add(n, scale(10, a))), m)
    breaks = add(scale(12, a), scale(3, hits))
    entries = add(scale(2, a), scale(4, add(breaks, a)))
    test(entries == add(scale(414, a), scale(36, n), scale(12, m)))
    test(414 <= 500 and 12 <= 36 <= 40)
    test(500 + 20 <= 600 and 40 + 10 <= 60)
    for k in (128, 1000, 10**7, 10**21):
        beta = F(1, 9 * k)
        tau = F(1, 10**8 * k)
        test(tau / beta == F(9, 10**8) < rate)
        test(beta < F(1, 128) < F(1, 32))
        test(-1 + 2 * (F(1, 8) + beta) + F(1, 16) < -F(1, 2))
    # For k >= 16 (d+m0), both jet inequalities have strict slack.
    test(F(17, 16 * 9) < F(1, 8))
    test(F(1, 16 * 9) < F(1, 100))
    test(F(1, 2) - F(1, 3) - F(1, 16) == F(5, 48) > F(3, 200))
    for d in range(2, 129):
        p = F(d - 1, 2)
        s = 2 * ((d + 4) // 4 + 1)
        test(s > F(d, 2) + 2 >= s - 2)
        b = s // 2 + 1
        test(4 * b <= d + 12 and 4 * b + F(2, 100) - (d + 30) < -10)
        D = 2 * s + d + 1
        net = (2 * d + 2) * (D + 3)
        half_order = 2 * (net + 3)
        test(net + F(1, 12) - F(2 * half_order, 3) < -2)
        for horizon in (1, 2, 5, 61, 1000, 10**12):
            q = horizon + 4 * s + 4 * d + 20
            m = q // 2
            test(q - p > m + s)
            test(1 + F(s, 32) - m + F(q + 1, 16) + F(q, 16) <= -F(q, 5))
            test(2 * (d + 1) + 4 * (horizon - p - 1) == 4 * horizon)
    test(F(1, 10) - F(1, 32) == F(11, 160))
    # If the reference length ratio is L0, the central shell is strictly
    # inside the common list, uniformly with a fixed positive fractional gap.
    for i in range(1, 81):
        ratio = 1 + F(i - 1, 10)
        lo, hi = F(1, 8) / ratio**3, F(1, 2) / ratio
        center = F(1, 4) / ratio**2
        test(lo < center / ratio <= center * ratio < hi)
        test(lo / ratio > 0 and hi * ratio == F(1, 2))


def directed_copies():
    """All possible target overlaps up to six retained source intervals."""

    def test(ok):
        require(ok, "copy deletion on directed graphs")

    for n in range(1, 7):
        choices = [tuple(j for j in range(-1, n) if j != i) for i in range(n)]
        for targets in product(*choices):
            adj = [0] * n
            for i, j in enumerate(targets):
                if j >= 0:
                    adj[i] |= 1 << j
                    adj[j] |= 1 << i
            left, picked = (1 << n) - 1, 0
            while left:
                vertex = next(
                    i
                    for i in range(n)
                    if (left >> i) & 1 and bin(left & adj[i]).count("1") <= 2
                )
                picked |= 1 << vertex
                left &= ~((1 << vertex) | adj[vertex])
            test(3 * bin(picked).count("1") >= n)
            test(
                all(
                    t < 0 or not ((picked >> t) & 1)
                    for i, t in enumerate(targets)
                    if (picked >> i) & 1
                )
            )


def scalar_recursion():
    """Test the capped recurrence and its path expansion on non-affine nearest-neighbor maps.

    For a quadratic map, its divided derivatives are exactly
    the derivatives at the midpoint.  Compare direct finite iterates
    and their recursively expanded capped increments.  A small limit
    on the number of iterations keeps rational numerators manageable.
    """

    def test(ok):
        require(ok, "nonlinear divided differences and capped observations")

    def run_model(bits, param):
        nsites = len(bits)

        def fun(i, x, y):
            if i < 0 or i >= nsites:
                return F(0)
            return (bits[i] + param) / 8 + ((x + 2 * y) ** 2 + x - 2 * y) / 4096

        @lru_cache(None)
        def iterate(i, r):
            if r <= 0 or i < 0 or i >= nsites:
                return F(0)
            return fun(i, iterate(i - 1, r - 1), iterate(i + 1, r - 1))

        @lru_cache(None)
        def path_increment(i, r):
            if i < 0 or i >= nsites:
                return F(0)
            if r == 1:
                return fun(i, F(0), F(0))
            x = (iterate(i - 1, r - 1) + iterate(i - 1, r - 2)) / 2
            y = (iterate(i + 1, r - 1) + iterate(i + 1, r - 2)) / 2
            dx = (2 * (x + 2 * y) + 1) / 4096
            dy = (4 * (x + 2 * y) - 2) / 4096
            test(max(abs(dx), abs(dy)) <= F(1, 64))
            return dx * path_increment(i - 1, r - 1) + dy * path_increment(i + 1, r - 1)

        for r in range(1, 6):
            for i in range(nsites):
                diff = iterate(i, r) - iterate(i, r - 1)
                test(path_increment(i, r) == diff)
                test(abs(diff) <= F(1, 32) ** (r - 1))
                test(abs(iterate(i, r)) <= 1)

        def observation(x, y):
            return param * x + x * y + 2 * y * y

        for a, b in product(range(6), repeat=2):
            tally = F(0)
            for r in range(1, 1 + max(a, b)):
                x = (iterate(2, min(r, a)) + iterate(2, min(r - 1, a))) / 2
                y = (iterate(3, min(r, b)) + iterate(3, min(r - 1, b))) / 2
                if a >= r:
                    tally += (param + y) * path_increment(2, r)
                if b >= r:
                    tally += (x + 4 * y) * path_increment(3, r)
            test(tally == observation(iterate(2, a), iterate(3, b)))
        iterate.cache_clear()
        path_increment.cache_clear()

    for bits in product((-1, 1), repeat=5):
        for param in (F(-2, 3), F(1, 5)):
            run_model(bits, param)


def weighted_stopping():
    def test(ok):
        require(ok, "tree majorant, stopping, and product dictionary")

    # Replace e by 3.  The tail majorant is
    # sum C*(1/32)^(r-1) * 3^r * 2^(r+1) = 64*C*sum(3/16)^r.
    for cm in (1, 100, 2**40, 10**100):
        cutoff = 0
        ratio = F(3, 16)
        while 64 * cm * ratio ** (cutoff + 1) > 1 - ratio:
            cutoff += 1
        test(64 * cm * ratio ** (cutoff + 1) / (1 - ratio) <= 1)
        for r in range(cutoff + 1, cutoff + 8):
            test(cm * F(1, 32) ** (r - 1) * 3**r * 2 ** (r + 1) == 64 * cm * ratio**r)
    for depth in range(1, 6):
        for costs in product(range(6), repeat=depth):
            n = sum(costs)
            stop = next(j for j, s in enumerate(costs) if depth * s <= n)
            test(sum(costs[: stop + 1]) <= n and depth * costs[stop] <= n)
            test(all(depth * s > n for s in costs[:stop]))
    # For exactly 3^r available increment types, count ordered products
    # by their total cost.  The upper bound also covers commuting products.
    ordered = [1]
    for n in range(1, 41):
        ordered.append(sum(3**r * ordered[n - r] for r in range(1, n + 1)))
        test(ordered[n] == 3**n * 2 ** (n - 1) <= 6**n)
    # Test the stopping policy with a budget different from the path cost.
    for depth in range(1, 5):
        for costs in product(range(5), repeat=depth):
            for budget in range(13):
                cost = 0
                for i, s in enumerate(costs):
                    cost += s
                    if cost > budget:
                        test(sum(costs[:i]) <= budget < cost)
                        break
                    if s * depth <= budget:
                        test(all(v * depth > budget for v in costs[:i]))
                        test(s <= F(budget, depth) and cost <= budget)
                        break
                else:
                    raise ArithmeticError("branch neither stopped nor pruned")
    # Same-record scalar errors, even with full mesh rather than half mesh.
    test(2 * (F(1, 8) + F(1, 4)) < 1)


def kernel_columns():
    """A rational finite-moment model of the Gaussian energy witness.

    Absorb exp(-|X|^2) into the mass at X on each side.  For this rescaled
    measure, use the degree-8 truncation of exp(2*X*Y) in one dimension.
    Check determinant selection under the original positive quadrature
    weights and the weighted Cauchy--Schwarz inequality.
    """

    def test(ok):
        require(ok, "moment energy and fixed-width column selection")

    supports = (
        ((F(-1), F(1, 3)), (F(-3, 4), F(2, 3))),
        ((F(-1, 5), F(1, 2)), (F(1, 4), F(1, 2))),
        ((F(1, 2), F(2, 5)), (F(1), F(3, 5))),
    )
    weights = [F(2**i, factorial(i)) for i in range(9)]

    def kernel(x, y):
        return sum(a * (x * y) ** i for i, a in enumerate(weights))

    def column(y):
        return tuple(sum(p * kernel(x, y) for x, p in mu) for mu in supports)

    def det3(cols):
        a, b, c = cols
        return (
            a[0] * (b[1] * c[2] - b[2] * c[1])
            - b[0] * (a[1] * c[2] - a[2] * c[1])
            + c[0] * (a[1] * b[2] - a[2] * b[1])
        )

    gram = [[sum(p * column(y)[i] for y, p in mu) for i in range(3)] for mu in supports]
    expected, biggest = F(0), F(0)
    for triple in product(*supports):
        det = det3([column(y) for y, _ in triple])
        expected += det * triple[0][1] * triple[1][1] * triple[2][1]
        biggest = max(biggest, abs(det))
    test(0 < det3(gram) == expected <= biggest)
    # A single common set of candidate centers. Test the Cramer ratios
    # for every replacement in a maximizing triple, then for the three
    # integrated columns (each measure in this example has mass one).
    candidates = [column(y) for mu in supports for y, _ in mu]
    best = max(product(candidates, repeat=3), key=lambda t: abs(det3(t)))
    volume = abs(det3(best))
    test(volume >= biggest > 0)
    for j in range(3):
        for col in candidates + gram:
            test(abs(det3(best[:j] + (col,) + best[j+1:])) <= volume)
    for v in product(range(-2, 3), repeat=3):
        if not any(v):
            continue
        quad = sum(gram[j][i] * v[i] * v[j] for i in range(3) for j in range(3))
        moments = [
            sum(v[i] * p * x**l for i in range(3) for x, p in supports[i])
            for l in range(len(weights))
        ]
        test(0 < quad == sum(w * m * m for w, m in zip(weights, moments)))
        for t in (-2, 0, 3):
            coeff = [F(t**j, factorial(j)) for j in range(len(weights))]
            integral = sum(c * m for c, m in zip(coeff, moments))
            test(integral**2 <= quad * sum(c * c / w for c, w in zip(coeff, weights)))
    # Dimension two gives the largest eta for any fixed b.
    for b in (3, 4, 17, 10000):
        xi = F(1, b + 2)
        xi_prime = F(1, b + 1)
        test(0 < xi < xi_prime < F(1, b) and b * xi_prime < 1)
        for k in (1, 100, 10**6):
            for tau in (F(1, 10**15), F(1, 100), F(1, 2), F(10)):
                eta = min(tau, F(1, k)) / (100 * (b + 3))
                test((1 + 2 * b) * eta < tau)
                test((1 + k * b) * eta < F(1, 8))
                test(F(7, 8) - b * eta > F(3, 4))


def chebyshev_tests():
    """Finite rational checks for the concentrating polynomial, not uniform bounds."""
    def cheb(t, n):
        x, y, dx, dy = F(1), t, F(0), F(1)
        for _ in range(n):
            x, y, dx, dy = y, 2 * t * y - x, dy, 2 * y + 2 * t * dy - dx
        return x, dx

    for ell in (1, 2, 3, 8, 15, 32):
        require(cheb(F(1), ell) == (1, ell**2), "Chebyshev endpoint derivative")
        for r in (F(1, 2), F(1, 4), F(1, 8)):
            diameter = F(2)

            def argument(radius):
                return 1 + 2 * (r**2 - radius**2) / (diameter**2 - r**2)

            norm, _ = cheb(argument(0), ell)
            w = (diameter + r) / (diameter - r)
            require(2 * norm == w**ell + w**(-ell), "exact Chebyshev normalization")
            require(argument(r) == 1 and argument(diameter) == -1, "radial endpoints")
            for radius in [F(i, 16) for i in range(33)] + [F(1, 4 * ell)]:
                value, slope = cheb(argument(radius), ell)
                testval = (value / norm)**2
                require(0 <= testval <= 1, "normalized square")
                require(abs(slope) <= ell**2 * norm, "sampled derivative bound")
                if radius >= r:
                    require(testval <= 1 / norm**2, "outside test radius")
                if radius <= F(1, 4 * ell):
                    require(testval >= F(1, 2), "near test center")


def coherent_records():
    def test(ok):
        require(ok, "coherent records versus signed sums")

    for x, y in product(range(1, 13), repeat=2):
        signed = unsigned = local = 0
        for labels in product((0, 1), repeat=4):
            term = 1
            for label in labels:
                term *= (x, -y)[label]
            signed += term
            unsigned += abs(term)
            if len(set(labels)) == 1:
                local += term
        test(signed == (x - y) ** 4 and unsigned == (x + y) ** 4)
        test(local == x**4 + y**4)
        if x == y:
            test(signed == 0 < local < unsigned)


def main():
    groups = [
        ("Schur elimination and flat recurrence", check_mixed_determinant),
        ("Riesz and transport algebra", check_riesz),
        ("integration by parts through order 24", check_ibp),
        ("wave, probability and signed-pair margins", check_budgets),
        ("expansion parameter, incidence and shell bounds", expansion_and_exponents),
        ("directed copy deletion", directed_copies),
        ("nonlinear recursion and divided differences", scalar_recursion),
        ("weighted stopping and products", weighted_stopping),
        ("Gaussian moments and column selection", kernel_columns),
        ("Chebyshev radial tests", chebyshev_tests),
        ("symbolic cancellation", check_cancellation),
        ("coherent classes and signed sums", coherent_records),
    ]
    initial = checks
    for title, run in groups:
        start = checks
        run()
        print(f"PASS {checks - start:6d}  {title}")
    print(f"PASS {checks - initial:6d}  exact assertions in {len(groups)} groups")
    print(
        "Scope: finite calculations only. The geometric and spectral proofs are analytic."
    )


if __name__ == "__main__":
    main()

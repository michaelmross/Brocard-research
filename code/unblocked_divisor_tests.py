"""Numerical checks for Unblocked Divisor Tests and the Cost of Localization.

Python 3.10+, standard library, without -O. The quadrature illustrates the
limiting formula. The exact checks below do not verify the distribution
theorems or assert that the asymptotic formulas hold at the sample root.
"""
from fractions import Fraction as F
from math import atanh, log, pi, sin, sqrt
from itertools import combinations, product
from cmath import exp


def integrate(f, a, b, n):
    # Composite Simpson rule.
    if b <= a:
        return 0.0
    assert n > 0 and n % 2 == 0
    h = (b - a) / n
    return h/3 * (f(a) + f(b)
                  + sum((2 + 2*(i % 2))*f(a+i*h) for i in range(1, n)))


def inverse(f, c, lo, hi):
    for _ in range(60):
        m = (lo+hi)/2
        if f(m) < c:
            lo = m
        else:
            hi = m
    return (lo+hi)/2


def triangle(n):
    a, b = .320, .325
    area = (b-a)**2/2
    def center(v):
        return v*(1-v/2)**2
    def edge(v):
        return v*.84*(1.16-v)

    def missed(c, mass):
        x0 = inverse(center, c, a, b)
        x1 = inverse(edge, c, a, b)
        def val(v, s):
            t = 1-v/2
            return 2*atanh(s/t)/(v*t) if mass else 2*s
        def middle(y):
            v = x0 + (x1-x0)*y*y
            s = min((v-a)/2, sqrt(max(0, (1-v/2)**2 - c/v)))
            return 2*(x1-x0)*y*val(v, s)
        return (integrate(middle, 0, 1, n)
                + integrate(lambda v: val(v, (v-a)/2), x1, b, n))

    total = missed(0, True)
    c = inverse(lambda d: -missed(d, True), -.00004, edge(a), center(b))
    keep = area - missed(c, False)
    return total, c, keep, keep/area, keep/log(2)**2, area/log(2)**2


def check_numbers():
    first, last = triangle(128), triangle(512)
    assert max(abs(x-y) for x, y in zip(first, last)) < 1e-10
    for name, x in zip(("2J", "c", "area", "fraction", "coefficient",
                        "exact coefficient"), last):
        print(f"{name:18s} {x:.14g}")
    assert .2720146 < last[3] < .2720147
    s = F(1, 20000)
    a, z, ell = F('.325'), F(1, 3)-s, 1-s
    assert 3*a < ell and z-a > F('.008') and 2-a-ell > F('.675')
    assert z/2-s > F('.16') and ell-a > F('.67')
    # For log(.325/.008) < 4 and log(1/.325) < 1.13.
    def exp_lower(x):
        t = ans = F(1)
        for j in range(1, 15):
            t *= x/j
            ans += t
        return ans
    assert exp_lower(F(4)) > a/F('.008')
    assert exp_lower(F('1.13')) > 1/a
    missing = 4*s*s*(1/F('.16')-1/a)/F('.67')**2
    grid = 7*F(1, 2**32)*4*F('1.13')/(F('.16')*F('.67'))
    assert missing + grid < F('0.00000015')
    print("Two density bounds", float(missing), float(grid))
    # pi>3.14, log 2<.694 and log(3.14)>1.14.
    # Bound log(2) by atanh series and log(3.14) from below by partial sum.
    def log_bounds(x):
        r = (x-1)/(x+1)
        v = 2*sum(r**j/j for j in range(1, 20, 2))
        return v, v + 2*r**21/(21*(1-r*r))
    assert log_bounds(F(2))[1] < F('.694')
    assert log_bounds(F('3.14'))[0] > F('1.14')
    cost = 6+4/F('3.14')*(33*F('.694')-F('1.14'))
    assert cost < 34
    print("Fourier cost <", float(cost))
    density = F(59, 128)-F(35, 128)*a/z
    assert density > F('.194')
    print("Label density lower limit", float(density))


def check_repair():
    a, b = F('.255'), F('.325')
    z, ell = F(1, 3)-F(1, 20000), 1-F(1, 20000)
    assert b < z < 2*a and 3*b < ell < 4*a
    assert 2-4*a < ell and 2-4*b > F('.45')
    assert 2-3*b > 1 and 4*b < 2
    bound = ((b-a)/b)**4/(12*(2-4*a))
    assert bound > F('.00018')
    # Count the admissible small-subset sizes and row choices.
    for sizes in product([a, b], repeat=4):
        extra = sum((-1)**k for k in range(1, 5)
                    for j in combinations(range(4), k)
                    if z < sum(sizes[i] for i in j) <= ell)
        choices = sum(1 for j in combinations(range(4), 3)
                      if sum(sizes[i] for i in j) <= ell)
        assert extra == 2 and 2*extra == choices == 4
    print("Five-factor error lower bound before repair", float(bound))


def check_fourier():
    # Explicit expansion on a smaller grid. The 2^32 construction is implicit.
    b = 16
    for lo in range(b):
        for hi in range(lo, b+1):
            coeff = [sum(exp(-2j*pi*r*k/b) for k in range(lo, hi))/b
                     for r in range(b)]
            for r in range(1, b):
                assert abs(coeff[r]) <= 1/(b*sin(pi*r/b)) + 1e-12
            for k in range(b):
                assert abs(sum(x*exp(2j*pi*r*k/b) for r, x in enumerate(coeff))
                           - (lo <= k < hi)) < 1e-12
    print("All grid intervals passed on 16 bins")


def check_cell():
    P = 1000037
    v, p, q = 89, 105319, 106693
    A, B, C = 11236786537, 9495671, 9373393
    f, g = 1000074001379, 1000074001391
    rows = [v*p*q, f, g, v*A, p*B, q*C]
    assert all(P*P < h < (P+2)**2 for h in rows)
    assert min(A, B, C) > P
    for r in [v, p, q, A, B, C, f, g]:
        assert r > 1 and all(r % j for j in range(2, int(sqrt(r))+1))
    assert P**64 < v**200 <= P**65 and P**167 < p**200 < q**200 <= P**168
    T = [sum(x*y for m, x in ((1, 1), (v, -1))
             for n, y in ((1, 1), (p, -1), (q, -1)) if h % (m*n) == 0)
         for h in rows]
    assert T == [0, 1, 1, 0, 0, 0]
    print("Six labels in the worked example", T)


def check_shapes():
    # Artificial exponents in units of 1/400. Use a slightly wider gap than
    # sigma so the invisible configurations also occur on this small grid.
    z, ell, a = 131, 395, 130
    counts = [0, 0]
    for v, w in combinations(range(4, a+1, 2), 2):
        if v+w <= z:
            continue
        for p in range(a+1, (800-v-w+1)//2, 2):
            q = 800-v-w-p
            if p >= q:
                continue
            # Evaluate the actual base and crossing rule at exponent height 1.
            kappa = 0
            for b, sign in ((0, 1), (p, -1), (q, -1)):
                if b > ell:
                    continue
                for part, mu in ((0, 1), (v, -1), (w, -1), (v+w, 1)):
                    if b+part <= 400:
                        kappa += sign*mu
                for d, mu in ((0, 1), (w, -1)):
                    if b+d <= 400 < v+b+d:
                        sizes = [v, d, b]
                        if any(sum(x for x, keep in zip(sizes, bits) if keep) <= z
                               and sum(x for x, keep in zip(sizes, bits)
                                       if not keep) <= ell
                               for bits in product([0, 1], repeat=3)):
                            kappa -= sign*mu
            initial = int(p <= ell)+int(q <= ell)
            assert 0 <= kappa <= initial
            if v+p <= ell:
                assert kappa == 0
                correction = 0
                for i, j in ((v, w), (w, v)):
                    for t in (p, q):
                        if i+t <= ell and j > i and i+j > z and j < 800-i-2*t:
                            correction += 1 + int(j >= 800-ell-i-t)
                assert initial - correction == kappa
                counts[0] += 1
            else:
                assert w-v <= 2*(400-ell) and p <= 400-v
                counts[1] += 1
    assert min(counts) > 0
    print("Exponent grid, visible and invisible", counts)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use standard Python without -O")
    check_numbers()
    check_fourier()
    check_repair()
    check_cell()
    check_shapes()

"""Check the exponents and two finite versions of the balanced parity weight.

Run with Python 3.10 or later, without -O. The proxy cutoffs and bin counts
exercise the construction, not its asymptotic estimates.
"""
from fractions import Fraction as Q


def check_exponents():
    for a, b, md, level in (
        (Q(1, 3), Q(3, 5), Q(7, 6), Q(".006")),
        (Q(".25"), Q(".80"), Q("1.05"), Q(".024")),
    ):
        terms = (md - Q(1, 5), 1 + (a - b + Q(1, 5))/2,
                 3*md/2 - 1 + level/2)
        total = max(terms) + 2*level
        assert total < 1
        print("Error exponent", max(terms), "after summation", total)


def check_slopes():
    # log 2 > 2/3 from the first term of 2 atanh(1/3).
    assert 4*Q(2, 3) > 2
    sigma = Q(1, 20000)
    assert Q('.008') + Q('.325') + sigma < Q(1, 3) - sigma

    # Boundary margins at zero epsilon. For the third row rmin applies
    # to the part with b <= 5/18, before the switch to M_3.
    for j, k, rho, rmin in ((5, 11, Q(4, 9), Q(41, 45)),
                            (4, 5, Q(5, 9), Q(31, 36)),
                            (3, 4, Q(2, 3), Q(5, 6)),
                            (2, 3, Q(9, 13), Q(10, 13))):
        u = Q(10, 9) if j != 2 else Q(15, 13)
        assert u-1 == (1-rho)/j
        gap = min(rmin/5, 4*rmin/5-Q(1, 2)) + (Q(1, k)-Q(1, 2))*rho
        assert gap >= 0
        print("Switch", rho, "lower margin at the boundary", gap)
    b, r, rho = Q(5, 18), Q(5, 6), Q(2, 3)
    u = b+r
    assert b/5 + 4*u/5 - Q(5, 6) - rho/6 == 0
    assert 4*b/5 + u/5 - Q(1, 3) - rho/6 == 0

    def power(x, j):
        s = j*x
        mean = rho - max(0, 1-s)
        huxley = min(rho, (rho-1+2*s)/3)
        gm = min(rho, rho/2+s/5, (rho-1+8*s/5)/2) if s < 1 else 0
        return max(mean, huxley, gm)/j

    # Subsequent powers have j*x >= 1 and yield at most rho/j.
    assert max(power(b, j) for j in range(1, 5)) == Q(1, 6)
    assert max(power(r, j) for j in range(1, 3)) == Q(1, 2)
    print("Boundary squared-size exponents 1/6 + 1/2 =", rho)


def cell(P, z, Z, bins, blocks):
    assert P % 2 == 1 and 1 < z < Z < P
    start, H = P*P + 1, 4*P + 3
    # Each lower divisor has already been divided out, so only primes act.
    rem = list(range(start, start+H))
    least, sign = rem.copy(), [1]*H
    for d in range(2, P+2):
        for i in range(-start % d, H, d):
            while rem[i] % d == 0:
                least[i] = min(least[i], d)
                sign[i] *= -1
                rem[i] //= d
    for i, r in enumerate(rem):
        if r > 1:
            sign[i] *= -1

    delta = [s if p > Z else 0 for s, p in zip(sign, least)]
    edits = 0
    for j in range(bins):
        lo, hi = j*H//bins, (j+1)*H//bins
        excess = sum(delta[lo:hi])
        pool = [i for i in range(lo, hi) if z < least[i] <= Z]
        assert len(pool) >= abs(excess)
        for i in pool[:abs(excess)]:
            delta[i] = -1 if excess > 0 else 1
        edits += abs(excess)
        assert sum(delta[lo:hi]) == 0

    # Independent compositeness test on the original integers.
    composite = bytearray(H)
    for d in range(2, P+2):
        j = -start % d
        composite[j::d] = b"\x01"*len(range(j, H, d))
    assert set(delta) <= {-1, 0, 1} and sum(delta) == 0
    assert all(x == -1 for x, c in zip(delta, composite) if not c)
    assert all(x == s for x, p, s in zip(delta, least, sign) if p > Z)
    for d in range(2, z+1):
        assert not any(delta[-start % d::d])
    assert (H-sum(composite), sum(p>Z for p in least), edits) == {
        1019: (290, 783, 57), 100151: (17535, 68509, 763)
    }[P]
    print(f"P={P} z={z} Z={Z} bins={bins} primes={H-sum(composite)}"
          f" core={sum(p>Z for p in least)} corrections={edits}")

    for a, b, c, d in blocks:
        assert 1 <= a < b <= 2*a and 1 <= c < d <= 2*c
        assert (b-1)**60000 <= P**19997 and (d-1)**20000 <= P**19999
        maximum = support = 0
        for m in range(a, b):
            for n in range(c, d):
                # Extremes of prefix sums give the largest absolute interval sum.
                t = low = high = 0
                for i in range(-start % (m*n), H, m*n):
                    t += delta[i]
                    low, high = min(low, t), max(high, t)
                    support += abs(delta[i])
                maximum += high - low
        assert maximum <= support
        if a*c > H:
            assert maximum == support
        print(f"  [{a},{b}) x [{c},{d}) sum of maxima={maximum}"
              f" absolute mass={support}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    check_exponents()
    check_slopes()
    cell(1019, 2, 13, 2, [(3, 6, 32, 64), (6, 9, 704, 960)])
    cell(100151, 2, 19, 8, [(17, 34, 1024, 2048), (26, 42, 16384, 32768)])

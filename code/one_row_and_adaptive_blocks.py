"""Check the exponent comparisons in One Row and Two Adaptive Coefficients.
Use standard Python 3.10+ without -O. No external dependencies.
"""
from fractions import Fraction as Q
from math import ceil, floor, log

sigma = Q(1, 20000)
theta = sigma/(1+sigma)


def crossing(d):
    return max((1+d)/2, min((2+8*d)/5, (3+2*d)/5))


def cap(b):
    # At rho=a+c*d, compare d against both row moments and solve
    # on each of the three linear branches.  Use exact arithmetic.
    i, j = floor(1/b), ceil(1/b)
    for lo, hi, a, c in [(0, Q(1, 11), Q(1, 2), Q(1, 2)),
                         (Q(1, 11), Q(1, 6), Q(2, 5), Q(8, 5)),
                         (Q(1, 6), Q(1, 3), Q(3, 5), Q(2, 5))]:
        assert crossing(Q(lo)) == a + c*lo
        assert crossing(hi) == a+c*hi
        d = max(a/(j-c), (i*b-1+a)/(i-c))
        if lo <= d <= hi:
            rho = crossing(d)
            assert max(rho/j, b-(1-rho)/i) == d
            # Check the margin at the switch and across the rho interval.
            # Use the exact lower envelope for the loss on the second factor.
            for r in [Q(x, 100) for x in range(10, 101)] + [rho]:
                H = max(0, (2*r-1+2*d)/3)
                G = max(0, r/2-(1-d)/5, r/2+Q(1, 2)-4*(1-d)/5)
                loss = min(d, H, G)
                assert max(r/j, b-(1-r)/i) >= loss
            return 1-b+d
    raise AssertionError(b)


def verify_rows():
    assert theta == Q(1, 20001)
    assert Q(1, 19)+Q(9, 10) == Q(181, 190)
    for b, end in ((Q(1,20), Q(19,20)+Q(1,39)),
                   (Q(1,10), Q(181,190)),
                   (Q(1,5), Q(78,85)),
                   (Q(1,4), Q(11,12)),
                   (Q(5,18), Q(8,9)),
                   (Q(1,3)-sigma, Q(35,39)-2*sigma/13)):
        assert cap(b) == end
        print("row", str(b), "endpoint", str(end), f"{float(end):.9f}")
    b = Q(199, 100)*sigma
    assert b-sigma < b/(2+b)
    assert Q(1, 2)+sigma/10 < (1+sigma/2-2*sigma/100)/2
    assert Q(1, 2)+Q(1, 10) < Q(2, 3)
    assert Q(1, 2)+Q(1, 1000)-Q(83, 100) < -Q(32, 100)
    print("worst guaranteed gap at 1.99 sigma", float(b/(2+b)-(b-sigma)))
    print("length subtraction constant", .8**float(theta)-.7**float(theta))


def check_lengths():
    # Integer version of the two subtraction and averaging identities.
    N = 10000
    signs = [1]*(N+1)
    prime = bytearray([1])*(N+1)
    for p in range(2, N+1):
        if prime[p]:
            v = p
            while v <= N:
                for n in range(v, N+1, v):
                    signs[n] *= -1
                    if n > p:
                        prime[n] = 0
                v *= p
    pref = [0]
    for s in signs[1:]:
        pref.append(pref[-1]+s)

    def S(y, h):
        return pref[y+h]-pref[y]

    for y in range(500, 9000, 41):
        for r in range(0, 61):
            for t in (75, 113, 140):
                assert S(y,r) == S(y,t+r)-S(y+r,t)
                assert S(y,r) == S(y,t)-S(y+r,t-r)
    print("Interval identities passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    verify_rows()
    check_lengths()

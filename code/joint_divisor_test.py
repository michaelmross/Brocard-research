"""Check the constants and a few finite prime rectangles. Python 3.10+, no packages."""
from math import isqrt
from functools import lru_cache
from fractions import Fraction as F
from itertools import product
from collections import Counter


def margins():
    # Bounded variable x denotes log_N of the number of one-spaced points.
    c = F("0.53")
    T = F("1.001")
    assert F(".3125") + F(".75") > 1
    assert F(".325") + 2 * F(".8375") == 2
    assert (2 - F(".325") - F(".8375")) == F(".8375")
    assert 2 - F(".3125") - F(".75") == 3 * F(".3125")
    e1 = (T - 2*F(".8375"))/3 + 5*c/12
    e2 = (4*T - 3*(2-F(".8375")) - c)/3
    alias = F("1.5")*(T-1) + max(F(".325")-F(".5"), F(".5")-F(".75"))
    assert e1 < -F(".003") and e2 < -F(".003") and alias < -F(".17")
    print("Large-value margins and root RMS margin:", -e1, -e2, -alias)


@lru_cache(None)
def log_bounds(num, den):
    # z=(x-1)/(x+1), 1<=x<=2. A separate floor for each series term.
    assert den <= num <= 2*den
    a, b = num-den, num+den
    T = 10**14
    low = sum(2*T*a**j // (j*b**j) for j in range(1, 32, 2))
    assert 2*T*a**33*b*b <= 33*b**33*(b*b-a*a)
    return low, low + 17


def integral(mesh=64):
    # Square tiles of side 1/D. Each term is rounded outward in units 1/S.
    D, S, T = 80*mesh, 10**18, 10**14
    a0 = a1 = b0 = b1 = 0
    for i in range(25*mesh, 26*mesh):
        for j in range(60*mesh, 67*mesh):
            h = 2*D-i-j
            # x=(s-v)/v decreases with v,t. Use opposite corners for bounds.
            l = log_bounds(h-2-i-1, i+1)[0]
            u = log_bounds(h-i, i)[1]
            small, big = i*j*(h-2), (i+1)*(j+1)*h
            a0 += S*D // big
            a1 += -(-S*D // small)
            b0 += S*D*l // (big*T)
            b1 += -(-S*D*u // (small*T))
    print("A", a0/S, a1/S, "B", b0/S, b1/S)
    print("A-B", (a0-b1)/S, (a1-b0)/S)
    print("Relative discrepancy", (a0-b1)/(a0+b1), (a1-b0)/(a1+b0))
    assert a0-b1 > S//500
    assert 100*(a0-b1) > 26*(a0+b1)


def root_floor(P, a, b=80):
    x = P**a
    lo, hi = 0, P+1
    while hi-lo > 1:
        mid = (lo+hi)//2
        if mid**b <= x:
            lo = mid
        else:
            hi = mid
    return lo


def test(P):
    assert P%2 == 1
    lo, hi = P*P, (P+2)**2-1
    v0, v1, p0, p1 = [root_floor(P, a) for a in (25, 26, 60, 67)]
    cap = max(p1, hi//(4*P+4))
    prime = bytearray(b"\1")*(cap+1)
    prime[:2] = b"\0\0"
    for p in range(2, isqrt(cap)+1):
        if prime[p]:
            prime[p*p::p] = b"\0"*((cap-p*p)//p+1)
    vs = [v for v in range(v0+1, v1+1) if prime[v]]
    assert vs

    @lru_cache(None)
    def factors(k):
        if prime[k]:
            return (k, -1)
        d = 2
        while k % d:
            d = 3 if d == 2 else d+2
        return d, -factors(k//d)[1]

    occupied = accepted = signed = raw = 0
    labels, hist = set(), Counter()
    for p in range(p0+1, p1+1):
        if not prime[p]:
            continue
        col = [0]*len(vs)
        for i,v in enumerate(vs):
            q = p*v
            if q <= hi-lo:
                continue  # at small roots only the part strictly above H is used
            k = hi//q
            if q*k <= lo:
                continue
            assert k - lo//q == 1
            vmin, sign = factors(k)
            occupied += 1
            col[i] = sign
            raw += sign
            if vmin >= v:
                assert q*k not in labels
                labels.add(q*k)
                accepted += 1
                signed += sign
        hist[tuple(col)] += 1
    best = max(sum(num*abs(sum(a*b for a,b in zip((1,)+tail, col)))
                   for col,num in hist.items())
               for tail in product((-1,1), repeat=len(vs)-1))
    assert abs(raw) <= best <= occupied and abs(signed) <= accepted
    print(f"P={P:,} rows={len(vs)} occupied={occupied:,} selected={accepted:,}"
          f" signed={signed:,} raw={raw:,} best={best:,}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required. Run without -O.")
    margins()
    integral()
    for P in (100151, 1000037, 10000139):
        test(P)

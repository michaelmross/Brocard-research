"""Exact finite checks for Cancellation with Two Adaptive Coefficient Sequences.
Python 3.10 or later, standard library only. Run without -O.
No numerical test here verifies the analytic estimates or RH.
"""
from collections import Counter
from fractions import Fraction as F
from math import comb, isqrt
from itertools import product
from functools import lru_cache


def exponents():
    sigma, a, b = F(1, 20000), F(1, 3) - F(1, 20000), F(".506")
    eta, extra = F(".0005"), F(".001")
    assert a + b < F(".84")
    alias = F(3, 2)*extra + max(a - F(1, 2), F(1, 2) - b)
    mesh = alias + eta
    loss = F(".001")
    exceptional = 1 + 2*(mesh + loss)
    assert (alias, mesh, exceptional) == (F("-.0045"), F("-.004"), F(".994"))
    assert exceptional < F(".995")
    assert min(loss/2, eta) > sigma/2
    smaller = extra/2 + (1 - F("1.16"))/2 + eta
    assert smaller < F("-.078")
    # In the small marked-prime range choose N large enough for U <= N^(sigma/10).
    theta = sigma/50
    assert 1 + sigma - sigma/10 - 3*theta > 1 + F(".8")*sigma
    assert F(2, 3) - sigma/10 - 3*theta > F(".66")
    assert F(".66") - 4*sigma/100 > F(".65")
    assert 2*(F(".5") + F(".4")*sigma) > 1 + 2*sigma/10
    assert 2*(F(".50") - F(".65")) + sigma/10 < 0
    assert 1 + sigma - sigma/8 > 1
    # Lower bound. q <= 2D^4, frequencies at most P^0.2.
    assert 1 - sigma + (F(".2") + 3*sigma - 1)/2 < F(".61")
    assert (1 + sigma)/2 < F(".61")
    assert F(".81") < 1 - 2*sigma
    assert F(".81") + 5*sigma < 1 + sigma
    assert 2*sigma < a
    print("RMS exponents before and after mesh, exceptional count exponent:",
          alias, mesh, exceptional)
    print("Lower exponent and RH upper exponent before epsilon:", 1 - sigma/2)


@lru_cache(None)
def liouville(n):
    sign, d = 1, 2
    while d*d <= n:
        while n % d == 0:
            n //= d
            sign = -sign
        d = 3 if d == 2 else d + 2
    return sign if n == 1 else -sign


def lambda_strip(lo, hi):
    # Factor every label in [lo, hi] by a segmented sieve.
    rem = list(range(lo, hi+1))
    signs = [1] * len(rem)
    cap = isqrt(hi)
    unused = bytearray([1])*(cap+1)
    for p in range(2, cap+1):
        if not unused[p]:
            continue
        for t in range(p*p, cap+1, p):
            unused[t] = 0
        for i in range((-lo) % p, len(rem), p):
            while rem[i] % p == 0:
                rem[i] //= p
                signs[i] *= -1
    return [s if r == 1 else -s for s, r in zip(signs, rem)]


def test(P):
    lo, hi = P*P + 1, (P+2)**2 - 1
    H = hi - lo + 1
    rows = range(24, 33)
    cols = range((3*P+15)//16, P//4+1)
    assert rows[0]*cols[0] > H
    assert 3*rows[-1] <= 4*rows[0] and 3*cols[-1] <= 4*cols[0]
    assert rows[-1]**3 < P and rows[-1]**60000 <= P**19997
    assert cols[-1]**20000 <= P**19999
    signs = lambda_strip(lo, hi)
    # First matrix, assembled from all multiples on each row.
    direct = [[0]*len(rows) for _ in cols]
    for i, m in enumerate(rows):
        for n in cols:
            q = m*n
            direct[n-cols[0]][i] = sum(signs[(-lo) % q::q])
    # Second matrix, by integer column and unique cofactor.
    hist = Counter()
    for n in cols:
        column = []
        for m in rows:
            k = hi//(m*n)
            v = 0 if k*m*n < lo else liouville(m)*liouville(n)*liouville(k)
            column.append(v)
        assert column == direct[n-cols[0]]
        hist[tuple(column)] += 1
    deg = Counter()
    for column, count in hist.items():
        deg[sum(map(abs, column))] += count
    mass = sum(d*num for d, num in deg.items())
    mean = sum(F(sum(comb(d, j)*abs(2*j-d) for j in range(d+1)), 2**d)*num
               for d, num in deg.items())
    # Optimize the second sequence separately for every first sequence.
    vals = []
    for tail in product((-1, 1), repeat=len(rows)-1):
        alpha = (1,) + tail
        vals.append(sum(cnt*abs(sum(a*x for a, x in zip(alpha, col)))
                        for col, cnt in hist.items()))
    assert F(sum(vals), len(vals)) == mean
    optimum = max(vals)
    assert 0 < mean <= optimum <= mass
    print(f"P={P}  positions={mass}  mean={mean} ({float(mean):.4f})"
          f"  separate={optimum}  joint={mass}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O to enable assertions")
    exponents()
    for root in (40001, 65537, 100151):
        test(root)

"""Finite six-label changes and exponent checks. Standard Python 3.10+.
Run without -O. Nothing here verifies the asymptotic distribution estimates.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from math import prod, isqrt


def check_exponents():
    upper, low, high = F(65, 200), F(167, 200), F(168, 200)
    assert 2 - 2*high == F(8,25)
    assert 2 - upper - high == low
    assert upper < F(1,3) - F(1,20000)
    assert 2 - high > F("1.155")
    assert (high - low)/(low*low) < F(".02")
    assert (upper - F(".32"))/(F(".32")*low) < F(".02")
    area = (high - low)**2 / 4
    lo, hi = area/(upper*high**2), area/(F(".32")*low**2)
    assert F(".000027") < lo < hi < F(".000029")
    print("Candidate density bounds:", lo, hi)
    assert 1 - 2*(F(".0035")-F(".0008")) < F(".995")
    assert (F(".0008")-F(".0005"))/2 > F(1,40000)
    assert F(".9998") < 1


def root(P, a, b=200):
    target = P**a
    lo, hi = 0, P+1
    while hi-lo > 1:
        mid = (lo+hi)//2
        if mid**b <= target:
            lo = mid
        else:
            hi = mid
    return lo


def divisors_with_factors(fs):
    for size in range(len(fs)+1):
        for group in combinations(fs, size):
            yield prod(group), group


def experiment(P):
    assert P%2
    bottom, H = P*P, 4*P+3
    top = bottom + H
    assert 1 < P < 2**5000  # ceil(P^(1/5000)) = 2 for these examples
    bins = [(bottom, bottom+H//2), (bottom+H//2, top)]
    vmin, vmax, pmin, pmax = (root(P,i) for i in (64,65,167,168))
    y = root(P,90)
    flags = bytearray(b"\1")*(P+3)
    flags[:2] = b"\0\0"
    for a in range(2,isqrt(P+2)+1):
        if flags[a]:
            flags[a*a::a] = b"\0"*((P+2-a*a)//a+1)
    ps = [j for j, x in enumerate(flags) if x]

    @lru_cache(None)
    def prime(n):
        assert 1 <= n <= top
        if n <= P+2:
            return bool(flags[n])
        for a in ps:
            if a*a > n:
                break
            if n%a == 0:
                return False
        return True

    assert vmin * pmin > H and vmax <= y < pmin
    vs = [j for j in ps if vmin < j <= vmax]
    large = [j for j in ps if pmin < j <= pmax]
    used, trades, expected = set(), [], Counter()
    candidates = 0
    for start, end in bins:
        next_prime = iter(h for h in range(start+1, end+1) if prime(h))

        def partner(r):
            for j in range(start//r+1, end//r+1):
                if j>P and r*j not in used and prime(j):
                    return (r, j)
            return None

        for v in vs:
            for p in large:
                if v*p<=H:
                    continue
                q = end//(v*p)
                if not (v*p*q > start and p < q <= pmax and prime(q)):
                    continue
                candidates += 1
                hit = (v,p,q)
                partners = [partner(r) for r in hit]
                if None in partners:
                    continue
                f, g = next(next_prime), next(next_prime)
                changes = [(hit,-1), ((f,),-1), ((g,),-1)]
                changes += [(entry,1) for entry in partners]
                for fs, _ in changes:
                    h = prod(fs)
                    assert start<h<=end and h not in used
                    assert all(prime(r) for r in fs) and len(set(fs))==len(fs)
                    used.add(h)
                expected[v*p] -= 1
                expected[v*q] -= 1
                trades.append(changes)

    delta, changes_by_min = Counter(), Counter()
    prime_change = 0
    for changes in trades:
        for fs, wt in changes:
            if len(fs)==1:
                prime_change += wt
            changes_by_min[min(y+1, min(fs))] += wt
            for d, sub in divisors_with_factors(fs):
                # On these factorizations, the only admissible divisors are
                # 1, the three selected primes, and the two v times large pairs.
                if any(x>P for x in sub):
                    continue
                if sum(x>pmin for x in sub)>1:
                    continue
                if sub:
                    assert min(sub) <= pmax
                delta[d] += wt
    delta = {d:s for d,s in delta.items() if s}
    assert delta == dict(expected) and all(x == -1 for x in delta.values())
    assert all(d>H for d in delta)
    assert not any(changes_by_min.values())
    assert prime_change == sum(delta.values()) == -2*len(trades)
    # Each remaining d = vp or vq has coefficient +1 in the original test.
    print(f"P={P:,}  candidates={candidates}  disjoint trades={len(trades)}"
          f"  nonzero moduli={len(delta)}  response={prime_change}")
    if trades:
        print("   First change:", trades[0])
    return candidates, len(trades)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use Python without -O")
    check_exponents()
    for P, expected in ((100151, (1, 0)), (1000037, (11, 4)),
                        (10000139, (37, 20))):
        assert experiment(P) == expected

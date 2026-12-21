"""Finite tests for 'Signed Row Estimates and Pairs of Distinct Hits'.
Python 3.9+, standard library only. The defaults reproduce the four rows in Section 8.
Optional example: python distinct_row_hits.py 1019 100151 1000037
Memory is linear in P. No files, network connections, or dependencies.
"""
from math import isqrt, sqrt
from sys import argv
from itertools import product


def stopped_identity():
    # Directly compare both sides on a small complete grid of cutoffs.
    for y, u in product((3, 5, 11, 23), (1, 2, 3, 6, 12)):
        a = [2, 3, 5, 7, 11, 13, 17, 19, 23]
        a = [p for p in a if p <= y]
        for l in range(1, 501):
            fac = [p for p in a if l % p == 0]
            total = 0
            for mask in range(1 << len(fac)):
                m, mu, last = 1, 1, 0
                for j, p in enumerate(fac):
                    if mask >> j & 1:
                        m, mu = m*p, -mu
                        if not last:
                            last = p
                if m <= u:
                    total += mu
                elif m // last <= u and all((l//m) % p for p in a if p < last):
                    total += mu
            if total != int(not fac):
                raise ArithmeticError('Stopped identity failed')


def check_root(p):
    if p < 9 or p % 2 == 0:
        raise ValueError('Give odd roots at least 9.')
    lo, hi = 1, p
    while hi-lo > 1:
        m = (lo+hi)//2
        if m**20 <= p**9:
            lo = m
        else:
            hi = m
    y = lo
    start, h = p*p+1, 4*p+3
    rough = bytearray([1])*(p+1)
    live = bytearray([1])*h
    # For every prime <= y remove all its multiples in both arrays.
    for q in range(2,y+1):
        if rough[q]:
            rough[q::q] = bytes(p//q)
            i = -start % q
            live[i::q] = bytes((h-1-i)//q+1)
    s = live.count(1)
    if not s:
        raise ArithmeticError('No survivors')
    rows = g = occ = f2 = diag = alt = 0
    unit = 10**20
    mass = occupied_mass = pos = neg = 0
    for l in range(2,p+1):
        if not rough[l]:
            continue
        rows += 1
        q = unit//l
        mass += q
        i = -start % l
        z = live[i::l].count(1)
        g += z
        if z:
            occ += 1
            occupied_mass += q
        diag += l*z
        f2 += l*z*(z-1)
        # Small roots: also enumerate pairs by their cofactor difference.
        if p < 5000 and z >= 2:
            hits = live[i::l]
            for j,b in enumerate(hits):
                if b:
                    alt += 2*l*hits[j+1:].count(1)
        v = (z*l-s)*unit//l
        pos += max(v,0)
        neg += max(-v,0)
    if p < 5000 and alt != f2:
        raise ArithmeticError('Direct pair count failed')
    if (g-occ)**2*unit > (mass+rows)*f2 or g*g*unit > (mass+rows)*(f2+diag):
        raise ArithmeticError('Cauchy inequality failed')
    if p==1000037 and (s,g,occ,rows)!=(358527,286944,53365,85066):
        raise ArithmeticError('Reference cell mismatch')
    # The integer bounds round upward the Cauchy estimates, giving
    # conservative certified lower bounds for the number of primes.
    def ceil_sqrt(a):
        return isqrt((a-1)//unit)+1 if a else 0
    cert = s-occ-ceil_sqrt((mass+rows)*f2)
    raw = s-ceil_sqrt((mass+rows)*(f2+diag))
    tighter = s-occ-ceil_sqrt((occupied_mass+occ)*f2)
    print('P, floor(y), S, G, B:', p,y,s,g,s-g)
    print('All rows, occupied rows, M, occupied mass:',rows,occ,mass/unit,occupied_mass/unit)
    print('F2, diagonal:',f2,diag)
    print('F2/S^2, diagonal/S^2, G/S, occupied/S:',f2/s**2,diag/s**2,g/s,occ/s)
    print('Raw and distinct-pair Cauchy estimates for G/S:',
          sqrt((mass/unit)*(f2+diag))/s,(occ+sqrt((mass/unit)*f2))/s)
    print('Lower bounds: raw, distinct, occupied mass, exact surplus:',
          raw,cert,tighter,s-g)
    print('Positive and negative discrepancy, absolute sum, signed sum:',
          pos/(s*unit),neg/(s*unit),(pos+neg)/(s*unit),(pos-neg)/(s*unit))
    print()


if __name__ == '__main__':
    stopped_identity()
    print('Stopped inclusion-exclusion verified on 10,000 inputs.')
    for root in (map(int,argv[1:]) if argv[1:] else (1019,100151,1000037,10000139)):
        check_root(root)

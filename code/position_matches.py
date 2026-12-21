"""Unit occupancy in square intervals. Python 3.9+, standard library.
python position_matches.py
python position_matches.py --through 5001 100151 1000037
Uses O(P) memory. The prime count is used only in the audit and weight test.
Add 10000139 to the list of roots for the largest row of the table.
"""
from fractions import Fraction as F
from math import isqrt
from argparse import ArgumentParser


def check(ok, *msg):
    if not ok:
        raise ArithmeticError(msg)


def iroot(n, k):
    lo, hi = 0, 1 << ((n.bit_length() + k - 1) // k)
    while hi-lo > 1:
        m = (hi+lo)//2
        if m**k <= n:
            lo = m
        else:
            hi = m
    return lo


def primes_to(p):
    flags = bytearray(b'\1')*(p+1)
    flags[:2] = b'\0\0'
    for d in range(2, isqrt(p)+1):
        if flags[d]:
            flags[d*d::d] = bytes((p-d*d)//d+1)
    return flags


def cell(p, report=False):
    check(p >= 9 and p % 2 == 1, p)
    y = iroot(p**9, 20)
    base, width = p*p+1, 4*p+3
    end = base+width-1
    prim = primes_to(p)
    rough = bytearray(b'\1')*width
    rows = bytearray(b'\1')*(p+1)
    repeated = bytearray(width)
    for a in range(2, p+1):
        if not prim[a]:
            continue
        if a <= y:
            j = -base % a
            rough[j::a] = bytes((width-1-j)//a+1)
            rows[a::a] = bytes(p//a)
        else:
            b = a*a
            j = -base % b
            if j < width:
                repeated[j::b] = b'\1'*((width-1-j)//b+1)
    live = rough.count(1)
    diag_labels = sum(x and rough[j] for j, x in enumerate(repeated))
    full = iroot(p**4, 3)
    qs = [p, iroot(p**6, 5), iroot(p**13, 10), max(p,full//2), full]
    # At all squarefree cells, replace a composite row by its column
    # exactly when that column is an eligible prime pair.
    hits = diag_hits = comp = 0
    # Scan prime rows in order. Only previous row indices <= sqrt(full)
    # can begin an eligible match. Each dictionary key is a label offset.
    seen = {}
    common = {}
    cols = {}
    added,removed = [0]*len(qs),[0]*len(qs)
    top = isqrt(end//(y+1))
    for a in range(y+1, p+1):
        if not rows[a]:
            continue
        j0 = -base % a
        if (base+j0)%2 == 0:
            j0 += a
        for j in range(j0, width, 2*a):
            if not rough[j]:
                continue
            hits += 1
            if repeated[j]:
                diag_hits += 1
            elif not prim[a]:
                comp += 1
                c = (base+j)//a
                if c <= full:
                    cols[c] = cols.get(c,0)+1
            elif a <= top:
                for u in seen.get(j,()):
                    c = u*a
                    if p<c<=full and a<(base+j)//c<=p:
                        common[c] = common.get(c,0)+1
                if a*a<=full:
                    seen[j] = seen.get(j,())+(a,)
    del seen
    # An eligible column has at least one match for every removed cell.
    for c,W in common.items():
        C = cols.get(c,0)
        check(W>=C,p,c)
        for i,Q in enumerate(qs):
            if c <= Q:
                added[i] += W
                removed[i] += C
    del common,cols
    b = live-hits+diag_hits-diag_labels+2*comp
    values = [b+2*(w-r) for w,r in zip(added,removed)]
    # Independent audit by primes through sqrt(end), which is p+1 (even).
    flags = bytearray(b'\1')*width
    count = bytearray(width)
    first = {}
    for a in range(2, p+1):
        if not prim[a]:
            continue
        j = -base % a
        flags[j::a] = bytes((width-1-j)//a+1)
        if a > y:
            for i in range(j+a*((base+j)%2==0),width,2*a):
                if rough[i] and not repeated[i]:
                    count[i] += 1
                    if count[i] == 1:
                        first[i] = a
                    elif count[i] == 2:
                        first[i] *= a
    pi = flags.count(1)
    missed = [0]*len(qs)
    # A squarefree label with exactly three prime hits is an inner
    # triple. All four prime factors of a quadruple are <= p.
    for i in (j for j in first if count[j]==3):
        for k,q in enumerate(qs):
            missed[k] += first[i]>q
    check(values[-1] == pi, p, values, pi)
    check(all(bq+2*t == pi for bq,t in zip(values,missed)), p, values, pi, missed)
    check(len(first)+diag_labels == live-pi,p)
    # Appendix. A squarefree survivor with exactly one prime hit
    # is a semiprime, and the hit identifies its smaller factor.
    p56, p84 = iroot(p**14,25), iroot(p**21,25)
    bands = [0,0,0]
    for j,a in first.items():
        if count[j] == 1:
            bands[int(a>p56)+int(a>p84)] += 1
    raw = sum(x*y for x,y in zip(bands,(94,100,37)))
    if raw >= 100*pi > 0:
        theta = F(100*pi,raw)
        increase = sum(theta*F(x,100)*y for x,y in zip((94,100,37),bands))
        check(increase == pi and 0<theta<=1,p)
        weighted = [live-(hits+increase)+diag_hits-diag_labels+2*(comp+w-r)
                    for w,r in zip(added,removed)]
        check(weighted==[-2*t for t in missed],p)
        # Test (11) with nonconstant discarded weights. Use deviations
        # +1 and -1 according to the label modulo 3, in units of raw.
        left, right = iroot(p**7,10), iroot(p**4,5)
        if p*p//right>width:
            row_delta=col_delta=unit=0
            for a in range(left+1,right+1):
                if not prim[a]:
                    continue
                for j in range(-base % a,width,a):
                    col = (base+j)//a
                    if not rough[j]:
                        diff = raw if (base+j)%3==0 else -raw
                        check(col>width and (base-1)//col+1==end//col==a)
                        col_delta += diff
                        row_delta += diff
                    elif not repeated[j] and count[j]==1:
                        check(first[j]==a)
                        row_delta += 100*pi
                        unit += 1
            audit = sum(count[j]==1 and left<a<=right for j,a in first.items())
            check(unit==audit and row_delta-col_delta==audit*100*pi,p)
            if report:
                print('  (11) unit count',audit,'gap',float(theta*audit))
    if report:
        print('  P',p,'bands',bands,'capacity',F(raw,100),'scale',
              float(F(100*pi,raw)) if raw else None,'feasible',raw>=100*pi>0)
    return [p,live,hits,diag_hits-diag_labels,comp,*values,pi]


def limit(u,n=6000):
    # Ordered log-simplex, divided by 3!, with all three exponents <=u.
    # Midpoint integration split at the kink. All logs have 1<=x<=20/9.
    d=F(9,20)
    lo=max(d,2-2*u)
    cut=min(u,max(lo,2-u-d))
    unit=10**18
    z=0
    for a,b in ((lo,cut),(cut,u)):
        if a==b:
            continue
        w=(b-a)/n
        for j in range(n):
            t=a+(2*j+1)*w/2
            h=max(d,2-t-u)
            x=(2-t-h)/h
            check(1<=x<=F(20,9))
            v=(x-1)/(x+1)
            # Fixed-point lower sums for log(x)=2 atanh(v). Rounding
            # and tail together cost < 200 units at this precision.
            y=unit*v.numerator//v.denominator
            power=y
            total=0
            for k in range(1,51,2):
                total += 2*power//k
                power = power*y*y//(unit*unit)
            z+=total*w/(3*t*(2-t))
    # |integrand''|<11 on each of the two smooth pieces.
    err=F(11,24*n*n)*(u-lo)**3 + F(200,unit)
    return z/unit-err,z/unit+err


def check_capacity():
    # Directed bounds for half the log of each rational ratio.
    c, k = F(4,3), F(137,100)
    bounds = [F(9,20),F(14,25),F(21,25),F(1)]
    lo = hi = F(0)
    for l,h,a in zip(bounds,bounds[1:],(F(94,100),F(1),F(37,100))):
        x = h*(2-l)/(l*(2-h))
        v = (x-1)/(x+1)
        check(0<v<1)
        y = sum(v**j/j for j in range(1,81,2))
        lo += a*y
        hi += a*(y+v**81/(81*(1-v*v)))
        if h < 1:
            check(1/k+a*(c-l)/(2*(2-l))<1)
        else:
            check(1+a<=k)
    check(F('.50793866')<lo<=hi<F('.50793867'),lo,hi)
    ratio=F(26,21)
    v=(ratio-1)/(ratio+1)
    test=sum(v**j/j for j in range(1,81,2))/(2*hi)
    check(test>F('.1051'))
    check((1-bounds[2])/(2-bounds[2])>F(2,15))
    print('Increment capacity per X, limiting value:',float(lo))


def checks():
    check_capacity()
    for b,target in [('1','0.11810575'), ('1.1','0.08934350'),
                     ('1.2','0.04415080'), ('1.25','0.01779534'),
                     ('1.3','0.00281786'), ('1.32','0.00045014')]:
        x,y=limit(2-F(b))
        check(F(target)-F('0.00000001')<x<=y<F(target)+F('0.00000001'),b)
        print('beta',b,'A lower/upper',f'{float(x):.10f}',f'{float(y):.10f}')
    # Exponent checks for the uniform estimate.
    check(F('0.99')-F('.670')>=F('.32'))
    check(F('1.001')-F('.660')<=F('.341'))
    check(F('.99')-4*F('.341')>F('-.39'))
    check(F('1.001')-4*F('.32')<F('-.27'))
    check(min(F('.27')/14,F('.32')/4-F('.39')/14)>F('.019'))
    check(F('.99')+F('.001')+12*F('.0001')<1)


if __name__ == '__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--through',type=int,default=501)
    parser.add_argument('roots',nargs='*',type=int)
    opts=parser.parse_args()
    checks()
    total=0
    for p in range(9,opts.through+1,2):
        cell(p)
        total+=1
    print('Odd roots audited:',total)
    print('P S G Drep C B(P) B(P^1.2) B(P^1.3) B(half) B(full) primes')
    for p in opts.roots or [29,1019,100151,1000037]:
        print(*cell(p, True))
    print('All checks passed.')

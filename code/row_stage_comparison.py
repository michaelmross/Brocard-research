"""Compare four estimates of the fixed-row share at 94 nested stages.

Python 3.9+, standard library only. Run python row_stage_comparison.py
or add --example to check only P=1000037. Use --csv PATH to write
one row per stage. The optional output file must not already exist.
Numerical comparisons in floating point, separate from the proof checker.
"""
from argparse import ArgumentParser
from csv import writer
from math import exp, fsum, isqrt, log, sqrt
from statistics import fmean, pstdev
from functools import lru_cache

REF = 1_000_037
ROOTS = range(1_000_001, 1_000_200, 2)
D = 0.45
EULER = 0.5772156649015328606
NAMES = ('constant', 'left', 'midpoint', 'product')


def require(condition):
    if not condition:
        raise ArithmeticError('Stage comparison check failed.')


def indices():
    n = ROOTS[-1]
    good = bytearray([1])*(n+1)
    good[:2] = b'\0\0'
    for p in range(2, isqrt(n)+1):
        if good[p]:
            good[p*p::p] = bytes((n-p*p)//p+1)
    small = [q for q in range(2, 504) if good[q]]
    require(small[-2:] == [499,503])
    # y is between 501 and 502 and the first exponent corresponds to 3.
    require(501**20 < ROOTS[0]**9 and ROOTS[-1]**9 < 502**20)
    require(3**10 <= ROOTS[0] and ROOTS[-1] < 5**10)
    good[:] = b'\1'*(n+1)
    for q in small[:-1]:
        good[q::q] = bytes(n//q)
    return small, [a for a in range(2,n+1) if good[a]]


SMALL, ROWS = indices()
PLUS_ONE = bytes(list(range(1,256))+[255])


def stages(p):
    # A live position stores one plus its hit count. Zero means deleted.
    # A row uses one or two factors above y. At most four such factors occur.
    h = 4*p + 3
    start = p*p + 1
    require(502**3 > p and 502**5 > (p+2)**2)
    live = bytearray([1])*h
    for a in ROWS:
        if a > p:
            break
        i = (-start) % a
        live[i::a] = live[i::a].translate(PLUS_ONE)
    s, b = h, 2*h-sum(live)
    v = 1.0
    for q, next_prime in zip(SMALL, SMALL[1:]):
        v *= 1.0-1.0/q
        i = (-start) % q
        part = live[i::q]
        removed = len(part)-part.count(0)
        s -= removed
        b -= 2*removed-sum(part)
        live[i::q] = bytes(len(part))
        if q >= 3:
            yield q, next_prime, v, s, b


def model(scale):
    # Buchstab recursion with trapezoids split at integers. Interpolate
    # linearly. The row integral uses midpoints split at t=2d.
    n, m = 24000*scale, 8000*scale
    w = [0.0]*(20*n+2)
    for j in range(n,2*n+1):
        w[j] = n/j
    acc = 0.0
    for j in range(2*n+1,20*n+2):
        acc += w[j-n-1]+w[j-n]
        w[j] = (n+0.5*acc)/j
    nodes = []
    for j in range(9*m//20,m):
        t = (j+0.5)/m
        f = (1+(log((t-D)/D) if t > 2*D else 0))/(m*t)
        nodes.append((2-t,f))
    mass = fsum(f for _,f in nodes)
    require(abs(mass-0.8092469224) < 1e-8)

    @lru_cache(maxsize=None)
    def curve(g):
        r = n/g
        k = int(2*r)
        den = w[k]+(2*r-k)*(w[k+1]-w[k])
        area = 0.0
        for u,f in nodes:
            x = u*r
            k = int(x)
            area += f*(w[k]+(x-k)*(w[k+1]-w[k]))
        return 1-area/den
    return mass, curve


def scores(obs, pred):
    # All stages have equal weight. Report population standard deviation.
    a, b = fmean(obs), fmean(pred)
    dev = [x-y for x,y in zip(obs,pred)]
    sd = pstdev(pred)
    cov = fmean((x-a)*(y-b) for x,y in zip(obs,pred))
    corr = cov/(pstdev(obs)*sd) if sd else None
    return (sqrt(fmean(z*z for z in dev)), corr, fmean(dev),
            pstdev(dev), min(dev), max(dev))


def compare(p, path, prediction, out=None):
    mass, curve = prediction
    mp = fsum(1/a for a in ROWS if a <= p)
    baseline, shift = 1-mp, mass-mp
    lp = log(p)
    obs, preds = [], [[] for _ in NAMES]
    for q,qnext,v,s,b in path:
        left = max(.10, log(q)/lp)
        right = min(D, log(qnext)/lp)
        mid = (left+right)/2
        product = min(D,max(.10,exp(-EULER)/(lp*v)))
        require(.10 <= left < right <= D)
        row = [baseline,curve(left)+shift,curve(mid)+shift,curve(product)+shift]
        obs.append(b/s)
        for values,value in zip(preds,row):
            values.append(value)
        if out is not None:
            out.writerow([p,q,s,s-b,b,b/s,left,mid,product]+row+[b/s-z for z in row])
    results = [scores(obs, col) for col in preds]
    minima = [path[col.index(min(col))][0] for col in preds[1:]]
    return results, minima, preds


def run(example, out):
    if out is not None:
        out.writerow(['P','q','S','G','B','share','g_left','g_midpoint','g_product']
                     + list(NAMES) + ['observed_minus_'+n for n in NAMES])
    model1 = model(1)
    ref = list(stages(REF))
    require(len(ref)==94 and min(ref,key=lambda t:t[4]/t[3])[3:]==(411874,81018))
    require(ref[-1][3:]==(358527,71583))
    res, qs, series = compare(REF,ref,model1,out)
    res2, qs2, refined = compare(REF,ref,model(2))
    difference = max(abs(x-y) for col,col2 in zip(series,refined) for x,y in zip(col,col2))
    require(difference < 2e-8 and qs==qs2)
    print('Largest change on doubling both meshes at the example:',difference)
    print('Reference P =',REF)
    print('Estimate, RMSE, correlation, bias, population SD, low, high, predicted minimum q')
    for name, values, q in zip(NAMES,res,[None]+qs):
        print(name,*[round(v,10) if v is not None else '-' for v in values],q or '-')
    print('Observed minimum q:',min(ref,key=lambda t:t[4]/t[3])[0])
    if example:
        return
    tests = []
    for p in ROOTS:
        if p == REF:
            continue
        path = list(stages(p))
        require(len(path)==94)
        tests.append(compare(p,path,model1,out)[0])
        if len(tests)%25 == 0:
            print('Additional cells checked:',len(tests),flush=True)
    print('Additional cells:',len(tests), 'Stages:',94*len(tests))
    print('Method, pooled RMSE, mean within-cell correlation, number of lowest-RMSE cells')
    for j,name in enumerate(NAMES):
        rms = sqrt(fmean(r[j][0]**2 for r in tests))
        corr = fmean(r[j][1] for r in tests) if j else '-'
        best = sum(r[j][0]==min(z[0] for z in r) for r in tests)
        print(name,rms,corr,best)
    print('Product vs constant, left, midpoint. Cells with strictly lower RMSE:',
          [sum(r[3][0] < r[j][0] for r in tests) for j in range(3)])


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--example', action='store_true', help='Only check the original cell.')
    parser.add_argument('--csv',help='New file to receive all stage values.')
    args = parser.parse_args()
    if args.csv:
        with open(args.csv,'x',newline='',encoding='utf8') as f:
            run(args.example,writer(f))
    else:
        run(args.example,None)

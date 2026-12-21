"""Verify the full-row note at P = 1,000,037 and enclose its constants.

Python 3.9+, no third-party packages. Run python fixed_row_surplus.py
This checks arithmetic independently of the conditional product estimate.
The floating-point comparisons in Appendix C use row_stage_comparison.py.
"""
from array import array
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from math import factorial, isqrt, log, prod

def check(ok):
    if not ok:
        raise ArithmeticError("A bound or a finite count failed.")

D = F(9,20)
def log_bounds(z):
    # log z = 2 atanh x, 0 <= x <= 1/2. Bound the tail geometrically.
    x = (z-1)/(z+1)
    check(0 <= x <= F(1,2))
    n = 24
    v = 0
    for j in reversed(range(n)):
        v = F(1,2*j+1) + x*x*v
    low = 2*x*v
    high = low + 2*x**(2*n+1)/((2*n+1)*(1-x*x))
    return low, high

@lru_cache(maxsize=None)
def h(s):
    check(2*D <= s <= 2-D)
    return tuple(2*x/s for x in log_bounds((s-D)/D))

def triple(t):
    a,b=h(2-t)
    return a/t, b/t

def quadruple(t):
    a,b=h(t)
    c,d=h(2-t)
    return a*c,b*d

def outside(t):
    a,b = h(t)
    return a/(2-t), b/(2-t)


def simpson(f, left, right):
    """Outward rounding of function values and Simpson's analytic error."""
    m, unit = 4096, 10**16
    step = (right-left)/m
    lo = hi = 0
    for i in range(m+1):
        a,b = f(left+i*step)
        weight = 1 if i in (0,m) else (4 if i%2 else 2)
        lo += weight*((a*unit)//1)
        hi -= weight*((-b*unit)//1)
    delta = 2500000*(right-left)**5/(180*m**4)
    return step*lo/(3*unit)-delta, step*hi/(3*unit)+delta


def report(title, interval, digits=10):
    """Verify the displayed decimal by rounding the two rational bounds."""
    l,r = interval
    power = 10**digits
    n = round(l*power)
    check(l <= r and abs(l*power-n) < F(1,2) and abs(r*power-n) < F(1,2))
    if title in printed:
        check(n == printed[title])
    print(f'{title:27} {n//power}.{n%power:0{digits}d}')


printed = {'c3': 2569849170, 'c4': 17985155, 'Outside triples / A': 207734119,
           'Composite-row cost / A': 261689583, 'Full surplus / A': 4752390733,
           'Prime-row surplus / A': 5014080316, 'Row measure': 809247}

# Derivative bounds in the accompanying note use normalized derivatives (j!).
check(24*36*3**4*sum((j+1)*(5-j) for j in range(5)) < 2500000)
check(24*18*3**4*sum(j+1 for j in range(5)) < 2500000)
check(log_bounds((2-2*D)/D)[1] < 1)
t0,t1 = simpson(triple,D,2-2*D)
q0,q1 = simpson(quadruple,2*D,2-2*D)
o0,o1 = simpson(outside,2*D,F(1))
r0,r1 = simpson(h,2*D,F(1))
b0,b1 = 1-2*t1/3-q1/2, 1-2*t0/3-q0/2
j0,j1 = o0+q0/4, o1+q1/4
# b_pr = 1 - 2 c3 - 3 c4 + outside. Use the shared terms only once.
pr0,pr1 = 1-2*t1/3-q1/4+o0, 1-2*t0/3-q0/4+o1
mass0 = log_bounds(1/D)[0]+r0/2
mass1 = log_bounds(1/D)[1]+r1/2
report('c3', (t0/3,t1/3))
report('c4', (q0/12,q1/12))
report('Outside triples / A', (o0,o1))
report('Composite-row cost / A', (j0,j1))
report('Full surplus / A', (b0,b1))
report('Prime-row surplus / A', (pr0,pr1))
report('Row measure', (mass0,mass1), 6)
report('Limiting baseline', (1-mass1,1-mass0), 10)

# The maximum W(1) on [2,3] is below w iff log(1/w)<w.
w = F(5672,10000)
check(log_bounds(1/w)[1] < w)
check(1+log_bounds(F(5,4))[0] > F(9,4)*F(54,100))
check(1+log_bounds(F(3,2))[0] > F(5,2)*F(56,100))
check(1+log_bounds(F(2))[0] > 3*F(56,100)+F(125,10000))
mass = F(80925,100000)
check(mass1 < mass)
s0, g0, eta = F(56,100), w*mass, F(1,10000)
check((F(82,100)*s0-g0)/D > (1+F(82,100))*eta)
check(2*((s0-g0)/D-2*eta) > F(44,100))
print('Coarse B/A lower bound before monotonicity:',float(2*((s0-g0)/D-2*eta)))
print('Lower (.82 S-G)/(2A):',float((F(82,100)*s0-g0)/D-F(182,100)*eta))


# Appendix B. Integer certificate on the continuous range.
# r = 1/g has mesh 1/R. t uses midpoint spacing 1/T.
# Table entries are integers in units 1/Q. Only displays use floats.
def verify_path():
    M, R, T, Q = 9000, 900, 2000, 10**12
    check(M % R == 0 and R % 9 == 0 and T % 20 == 0)
    check(log_bounds(F(5,4))[1]+F(1,81) < F(24,100))
    derivative_floor = s0 - F(3,5)*mass - (F(9,11)-F(3,5))*F(24,100)
    check(derivative_floor > F(2,100))
    print('Lower bound on derivative of limiting B/(2A) in r:', float(derivative_floor))

    # omega[i] approximates Q omega(i/M). For i>2M integrate the
    # piecewise-linear table from 1 through i/M-1, rounding once.
    omega = [0]*(20*M+1)
    for i in range(M,2*M+1):
        omega[i] = Q*M//i
    total = 0
    for i in range(2*M+1,20*M+1):
        j = i-M
        total += omega[j-1]+omega[j]
        omega[i] = (2*M*Q+total)//(2*i)
    check(min(omega[M:]) > 0 and max(omega) <= Q)

    # For i/R times (2-t) and t=(2j+1)/(2T), the scaled index
    # M*i/R*(2-t) is i*(4T-2j-1)/den. The integral splits at t=.9.
    check(2*T % (M//R) == 0)
    den = 2*T//(M//R)
    weights = []
    for j in range(9*T//20,T):
        t = F(2*j+1, 2*T)
        l,u = log_bounds((t-D)/D) if t >= 2*D else (0,0)
        v = ((1+l)*Q/t)//1
        check(v > 0 and v <= (1+l)*Q/t and (1+u)*Q/t-v < 2)
        weights.append((4*T-2*j-1, v))
    check(len(weights) == 11*T//20 and sum(wt for _,wt in weights) <= T*Q)

    # Uniform table, node and between-node errors for H_a.
    we = F(7,4*M*M)+F(10,Q)
    ne = F(11,20)*F(36,24*T*T)+2*we+F(2,Q)
    full = ne+F(3,8*R*R)
    check(ne < F(26,10**8) and full < F(73,10**8))
    # On the unit interval [6,7], compare max/min table values using
    # linear interpolation, then contract on [7,8],...,[10,11].
    segment = omega[6*M:7*M+1]
    osc6 = F(max(segment)-min(segment),Q)+2*we
    check(osc6 < F(27,10**8))
    osc10 = F(27,10**8)*F(factorial(7),factorial(11))
    gap = mass*osc10/s0
    check(gap < F(5,10**11))
    print('Grid plus interpolation, osc [6,7]:',float(osc6))
    print('Limiting share minus baseline, upper bound in absolute value at g=.1:',float(gap))
    print('R(.1) enclosure:',float(1-mass1-gap),float(1-mass0+gap))
    print('Node and full error bounds:',float(ne),float(full))

    # Store exact scaled center pairs for applications to all thresholds.
    # Dividing by unit gives approximations to omega(2r), integral.
    unit = den*T*Q*Q
    pairs = []
    for i in range(20*R//9,10*R+1):
        integral = 0
        for j,weight in weights:
            k,rem = divmod(i*j,den)
            integral += weight*((den-rem)*omega[k]+rem*omega[k+1])
        denom = omega[2*i*(M//R)]*den*T*Q
        pairs.append((denom,integral,i))
    check(len(pairs)==7001)

    def residual(c, direction):
        # c denotes one million times the desired ratio.
        f, i = direction(((10**6-c)*z-10**6*val,i) for z,val,i in pairs)
        return F(f,10**6*unit),i

    lo,ileft = residual(188968,min)
    hi,iright = residual(190918,max)
    lower_witness,il = residual(188971,min)
    upper_witness,iu = residual(190915,max)
    check(lo > F(91,10**8) and hi < -F(116,10**8))
    check(lower_witness < -F(76,10**8) and upper_witness > F(51,10**8))
    check(il == 2201 and iu == 2897)
    print('Grid min H_.188968 and max H_.190918:',float(lo),float(hi))
    print('Witness H_.188971, g:',float(lower_witness),F(R,il))
    print('Witness H_.190915, g:',float(upper_witness),F(R,iu))
    print('Certified continuous minimum in (0.188968, 0.188971)')
    print('Certified continuous maximum in (0.190915, 0.190918)')
    # Removing still smaller absolute errors in S/(2A) and G/(2A)
    # transfers the strict bounds to individual cells off one exceptional set.
    eta_path = F(1,10**9)
    check((min(lo,-hi)-full)*F(20,9) > 2*eta_path)
    check(b0-4*eta_path > F(4752,10000))
    print('B/A lower bound using monotonicity and the stated input:',
          float(b0-4*eta_path))


verify_path()

# Independent finite check. For a fixed row d every multiple is counted
# once if it survived the current sieve. The endpoints are excluded.
P=1000037
start=P*P+1
H=4*P+3
sieve=bytearray([1])*(P+2)
sieve[0:2]=b'\0\0'
def clear(vec,first,step):
    if first<len(vec):
        vec[first::step]=bytes((len(vec)-1-first)//step+1)
for p in range(2,isqrt(P+1)+1):
    if sieve[p]:
        clear(sieve,p*p,p)
primes=[p for p in range(2,P+2) if sieve[p]]
check(14**2500<=P**489<15**2500)
check(501**20<=P**9<502**20)
rows=bytearray([1])*(P+1)
rows[0:2]=b'\0\0'
for p in primes:
    if p>501: break
    clear(rows,p,p)
live=bytearray([1])*H
def hits(cutoff):
    prime_hits = composite_hits = 0
    covered = bytearray(H)
    for d in range(2,P+1):
        if not rows[d]:
            continue
        i = (-start)%d
        count = live[i::d].count(1)
        if sieve[d]:
            prime_hits += count
        else:
            composite_hits += count
        covered[i::d] = live[i::d]
    s = live.count(1)
    b = s-prime_hits-composite_hits
    ncovered = covered.count(1)
    redundant = prime_hits+composite_hits-ncovered
    print('Through',cutoff,'S, prime hits, composite hits, all-row surplus:',
          s,prime_hits,composite_hits,b)
    return s,prime_hits,composite_hits,b,ncovered,redundant


for p in primes:
    if p > 14:
        break
    clear(live,(-start)%p,p)
early = hits(14)
check(early[:4] == (767260,606748,7830,152682))
for p in primes:
    if 14 < p <= 501:
        clear(live,(-start)%p,p)
        if p == 223:
            check(hits(223)[:4] == (411874,326615,4241,81018))
late = hits(501)
check(late[:4] == (358527,283389,3555,71583))
# Factor all final survivors. Each nonunit remainder after sieving
# through P+1 is prime and strictly larger than P.
residuals = array('Q', (start+i if flag else 0 for i,flag in enumerate(live)))
patterns = bytearray(H)
for p in primes:
    if p <= 501:
        continue
    for i in range((-start)%p,H,p):
        n = residuals[i]
        if n:
            multiplicity = 0
            while n%p == 0:
                n //= p
                multiplicity += 1
            check(multiplicity in (1,2,3))
            patterns[i] += 5**(multiplicity-1)
            residuals[i] = n
    clear(live,(-start)%p,p)
pi = live.count(1)
check(pi == 144970)
for row in (early,late):
    s,ph,ch,b,ncovered,redundant = row
    missing = s-pi-ncovered
    check(b == pi+missing-redundant)
    print('Uncovered composites, redundant hits:',missing,redundant)
check(late[4] == late[0]-pi)

# The three base-5 digits record the counts of exponents 1, 2, 3.
classes = Counter()
for n,code in zip(residuals,patterns):
    if not n:
        continue
    out = int(n > 1)
    check(not out or n > P)
    signature = (3,)*(code//25)+(2,)*(code//5%5)+(1,)*(code%5+out)
    check(1 <= sum(signature) <= 4)
    classes[signature,out] += 1

print('Exponents, outside flag, labels, surplus, composite hits')
total = co = correction = 0
for (key,out),count in sorted(classes.items()):
    tau = prod(e+1 for e in key)
    check(tau%2 == 0)
    occupied = tau//2-1
    composite_hits = occupied-(len(key)-out)
    check(composite_hits >= 0)
    print(key,out,count,count*(1-occupied),count*composite_hits)
    total += count*(1-occupied)
    co += count*composite_hits
    if key[0] > 1:
        correction += count*(1-occupied)
check((total,co,correction) == (71583,3555,-155))
check(classes[(1,),1] == pi)
check(classes[(1,1,1),0] == 33139 and classes[(1,1,1),1] == 2787)
check(classes[(1,1,1,1),0] == 230)
check(classes[(2,1),1] == 44 and classes[(2,1),0] == 43)
check(classes[(2,1,1),0] == 17)
check(sum(c for (key,_),c in classes.items() if key[0]>1) == 104)
check(early[0]-pi-early[4] == 204953 and early[5] == 197241)
check(late[5] == 73387 and sum(classes.values()) == late[0])
check(late[0]-late[1] == 75138)
print('Observed B/A and composite cost/A:',total*log(P**2)/H,co*log(P**2)/H)

# Check every sieve state in [P^.10, P^.45] without resieving each time.
def finite_path():
    check(3**10 <= P < 4**10)
    # No eligible row contains more than two factors, and a label has
    # at most four factors exceeding 501, so a byte per label suffices.
    check(502**3 > P and 502**5 > (P+2)**2)
    count = bytearray(H)
    for r in range(2,P+1):
        if rows[r]:
            for i in range((-start)%r,H,r):
                count[i] += 1
    alive = bytearray([1])*H
    sc, gc = H, sum(count)
    path = []
    for p in primes:
        if p > 501:
            break
        for i in range((-start)%p,H,p):
            if alive[i]:
                alive[i] = 0
                sc -= 1
                gc -= count[i]
        if p >= 3:
            path.append((F(sc-gc,sc),sc-gc,p,sc,gc))
        if p in (13,499):
            row = early if p == 13 else late
            check((sc,gc)==(row[0],row[1]+row[2]))
    check(len(path)==94)
    m = min(path)
    least = min(path,key=lambda x:x[1])
    print('States, min B/S, decimal, prime, S, G, B:',len(path),m[0],float(m[0]),m[2],m[3],m[4],m[1])
    print('Smallest B, attained after:',least[1],least[2])
    check(m[1:] == (81018,223,411874,330856) and least[2] == 499)
    up = sum(s[1]>r[1] for r,s in zip(path,path[1:]))
    check(up==0)
    print('Upward steps of B:',up)
    return path


def reciprocal_check(path):
    # Each floor loses less than one unit. No floating-point decisions.
    unit = 10**20
    def reciprocal_band(isprime):
        total = n = 0
        for i in range(2,P+1):
            if rows[i] and bool(sieve[i]) == isprime:
                total += unit//i
                n += 1
        return F(total,unit), F(total+n,unit), n
    p0,p1,pc = reciprocal_band(True)
    c0,c1,cc = reciprocal_band(False)
    check((pc,cc)==(78406,6660))
    m0,m1 = p0+c0,p1+c1
    report('Prime reciprocal sum',(p0,p1),10)
    report('Composite reciprocal sum',(c0,c1),10)
    report('Total reciprocal sum',(m0,m1),10)
    report('Finite baseline',(1-m1,1-m0),10)
    delta0,delta1 = mass0-m1,mass1-m0
    report('Finite shift',(delta0,delta1),10)
    l,u = log_bounds(1/D)
    report('Prime share of shift', ((l-p1)/delta1,(u-p0)/delta0),6)
    # A subtraction of the difference in row masses is a diagnostic only.
    lower,upper = F(188968,10**6), F(190918,10**6)
    buckets = [0,0,0]
    for share,bb,p,sc,gc in path:
        lo,hi = share-delta1,share-delta0
        if hi < lower:
            buckets[0]+=1
        elif lo > upper:
            buckets[2]+=1
        else:
            check(lo > lower and hi < upper)
            buckets[1]+=1
        if p in (3,5,13,223,499):
            print('p, S, G, B/S, residual, shifted share:',p,sc,gc,float(share),
                  float(share-1+m0),float(lo))
    check(buckets==[26,65,3])
    check(max(path)[2]==499 and min(path)[2]==223)
    print('Shifted stages below, inside and above continuous band:',buckets)
    print('Residual extremes:',float(min(path)[0]-1+m0),float(max(path)[0]-1+m1))

reciprocal_check(finite_path())
print('Checks passed.')

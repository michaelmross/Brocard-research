"""Finite checks for Can Separate Coefficients Correct Unique Multiples? (v3)
Run with Python 3.10+ (no packages). These checks do not prove density estimates.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import product, combinations, permutations
from math import factorial, comb
import sys

if not __debug__:
    sys.exit("Run without -O so all assertions are enabled.")

def show(name, value):
    print(f"{name:40} {float(value):.12f}")

# Types refer to exponents. A z is a single prime. An xy is a product.
shapes = ["xzz", "xxyz", "xxxyy"]
short = ("", "x", "y", "z", "xx", "xy", "xxx")
expected = [(-2, 1, 0, 1, 0, 0, 0),
            ( 0,-1,-1, 1, 1, 1, 0),
            ( 4,-2,-2, 0, 0, 1, 1)]
multiplicity = [2, 2, 12]
sign = [1, -1, 1]

# Check all pairs of disjoint subsets of slots, including empty row/column.
# Complementary divisors have exponent sum 2 on the limiting plane.
x_up, y_up, z_up = F(".310"), F(".664"), F(".888")
max_short = max(x_up, y_up, z_up, 2*x_up, F(".888"), F(".844"))
assert max_short == F(".888")
assert 2 - max_short == F("1.112")
assert F(".224") * 2 > F(1,3) and (2-x_up)/2 > F(".84")
assert 2-x_up-z_up == F(".802")
resp = Counter()
for idx, h in enumerate(shapes):
    nslots = len(h)
    def name(mask):
        return "".join(a for i, a in enumerate(h) if mask >> i & 1)
    allmask = (1 << nslots) - 1
    divs = list(range(1 << nslots))
    ds = [d for d in divs if name(d) in short]
    for d in divs:
        assert (d in ds) != ((allmask ^ d) in ds)
    assert multiplicity[idx] == factorial(h.count("x")) * factorial(h.count("y")) * factorial(h.count("z"))
    # The split (v,J) exists whenever vJ crosses, and every short d has a base.
    assert sum((-1)**d.bit_count() for d in ds
               if (d & 1 or (d | 1) in ds)) == 0
    for j in ds:
        b = sum((-1)**((j ^ d).bit_count()) for d in ds if j & d == j)
        assert b == expected[idx][short.index(name(j))]
    tally = Counter()
    for mask in product((0, 1, 2), repeat=nslots):
        m = sum(1 << i for i, v in enumerate(mask) if v == 1)
        n = sum(1 << i for i, v in enumerate(mask) if v == 2)
        if name(m) in ("", "x") and n in ds and (m | n) not in ds:
            tally[name(m), name(n)] += 1
    assert tally == [Counter({("x","z"):2}),
                     Counter({("x","z"):2, ("x","xy"):2}),
                     Counter({("x","xy"):12})][idx]
    print(h, "unique-product positions", dict(tally))
    for k, v in tally.items():
        resp[k] += F(sign[idx]*v, multiplicity[idx])
assert all(n == 0 for n in resp.values())
assert sum(F(12*sign[i]*expected[i][0], multiplicity[i]) for i in range(3)) == -8


# Track all five named source slots (0,1,2 small, 3,4 medium).
# A visible prime is encoded by the tuple of slots merged to produce it.
# A divisor is a tuple of visible primes. Thus a merged prime z and
# a product of two visible primes xy are always kept distinct.
def kind(block):
    if len(block)==1:
        return "x" if block[0]<3 else "y"
    assert len(block)==2 and block[0]<3
    return "s" if block[1]<3 else "z"  # s denotes xi
def key(blocks):
    return tuple(sorted(tuple(sorted(g)) for g in blocks))
def subgroups(h):
    for r in range(len(h)+1):
        yield from combinations(h,r)
def roles(d):
    return "".join(sorted(kind(g) for g in d))
def named_source():
    X=(0,1,2)
    Y=(3,4)
    yield 'C',1,key([(i,) for i in X+Y])
    for i in X:
        pair=tuple(j for j in X if j!=i)
        yield 'R',1,key([(i,),(3,),(4,),pair])
        for j,k in permutations(Y):
            yield 'A',1,key([(i,),(pair[0],j),(pair[1],k)])
            yield 'B',-1,key([(pair[0],),(pair[1],),(k,),(i,j)])
            yield 'S',-1,key([(i,j),(k,),pair])

active=set(short)|{'s','sx'}
families=Counter()
coeff=Counter()
private=Counter()
baseline=Counter()
for htype,sgn,h in named_source():
    families[htype]+=1
    assert sorted(i for p in h for i in p)==list(range(5))
    small=[g for g in h if kind(g)=="x"]
    ds={d for d in subgroups(h) if roles(d) in active}
    for d in subgroups(h):
        other=tuple(g for g in h if g not in d)
        assert (d in ds)!=(other in ds)
    for row in [()]+[(g,) for g in small]:
        for col in ds:
            if set(row)&set(col): continue
            if key(row+col) not in ds:
                assert htype in 'ABC' and roles(row)=='x' and roles(col) in ('z','xy')
                # The still hidden pair of slots is the cofactor.
                private[row,col]+=sgn
    mu_sum=sum((-1)**len(d) for d in ds)
    assert mu_sum==dict(A=-2,B=0,C=4,R=0,S=-2)[htype]
    if small:
        for least in small:
            left=sum((-1)**len(d) for d in ds
                     if least in d or key(d+(least,)) in ds)
            assert left==0
        baseline[htype]+=sgn*mu_sum
    for j in ds:
        coeff[j]+=sgn*sum((-1)**(len(d)-len(j)) for d in ds if set(j)<=set(d))
assert families==Counter(A=6,B=6,C=1,R=3,S=6)
assert sum(baseline.values())==-8
assert len(private)==24 and not any(private.values())
net={'':4,'x':2,'y':-2,'xx':-2,'xxx':1,'xy':0,'z':0,'s':-2,'sx':1}
for j,v in coeff.items():
    assert v==net[roles(j)],(j,v)
assert Counter(roles(j) for j in coeff)==Counter({'':1,'x':3,'y':2,'xx':3,
                                                'xxx':1,'xy':6,'z':6,'s':3,'sx':3})
print("Named-slot identities",dict(families),"net loads by type",net)
print("Private position identities",len(private),"short coefficients",len(coeff))

# Integrate the ordered five-slot density on a four-simplex.
# The five affine factors are in units of 1/12000. The four variables
# correspond to 4u,2v,6d and the slack, all divided by .172.
def five_slot():
    scale=12000
    step=2064
    slots=[
        (2688,1032,1032,688,688),
        (2688,516,1032,688,688),
        (2688,516,0,688,688),
        (7968,-1032,-1032,-688,-1032),
        (7968,-1032,-1032,-1376,-1032),
    ]
    assert F(step,scale)==F(".172")
    for i in range(5):
        assert sum(row[i] for row in slots)==(2*scale if i==0 else 0)
    # Check the affine coordinates from s, u, v and d.
    for k in range(5):
        x1,x2,x3,y1,y2=(row[k] for row in slots)
        assert x1+x2+x3==(8064 if k==0 else step)
        assert 4*(x1-x2)==step*(k==1) and 2*(x2-x3)==step*(k==2)
        assert 3*(y1-y2)==step*(k==3)
    zero=(0,0,0,0)
    poly={zero:1}
    def mean(poly):
        return sum(F(24*c*factorial(i)*factorial(j)*factorial(k)*factorial(l),
                     factorial(4+i+j+k+l)) for (i,j,k,l),c in poly.items())
    moments=[F(1)]
    for h in range(1,5):
        for row in slots:
            out=Counter()
            for key,value in poly.items():
                out[key]+=value*row[0]
                for i,a in enumerate(row[1:]):
                    if a:
                        q=list(key)
                        q[i]+=1
                        out[tuple(q)]+=a*value
            poly=dict(out)
        moments.append(mean(poly)/scale**(5*h))
    def residual_power(h):
        return sum(comb(h,k)*(-150)**k*moments[k] for k in range(h+1))
    volume=F(".172")**4/3456
    lower=volume*150*sum(residual_power(h) for h in range(4))
    upper=lower+volume*residual_power(4)/(F(".224")**3*F(".549")**2)
    assert lower>F(".0000366515") and upper<F(".0000366551")
    show("Full region T lower",lower)
    show("Full region T upper",upper)
    return lower,upper
lower,upper=five_slot()

# Domain, multiplicities and short bounds.
def exp_lower(t):
    return sum(t**i/factorial(i) for i in range(9))
p,q=F(".326"),F(".20")
assert 2-2*F(".888")==F(".224")
assert F(".888")-1+F(".844")/2==F(".310")
assert 2-F(".888")-2*F(".844")/3>F(".549")
assert F(".888")-F(".224")==F(".664")
assert 2*F(".224")==F(".448") and 2*F(".310")==F(".620")
assert exp_lower(p)>F(310,224) and exp_lower(q)>F(664,549)
# Re-evaluate all 2^6 assignments of long/short status to the mixed indices.
# Some patterns need not be geometrically feasible. In R, x+xi is always short.
pairs=[(i,j) for i in range(3) for j in (3,4)]
for bits in product((0,1),repeat=6):
    long={ij for ij,b in zip(pairs,bits) if b}
    altered=coeff.copy()
    for family,sign,h in named_source():
        if family!='R':
            continue
        i=next(g[0] for g in h if kind(g)=='x')
        if any(m==i for m,n in long):
            continue
        ds=[d for d in subgroups(h) if roles(d) in active]
        for j in ds:
            charge=sum((-1)**(len(d)-len(j)) for d in ds if set(j)<=set(d))
            altered[j]-=charge
    for j,value in altered.items():
        role=roles(j)
        if role=='xy':
            pair=tuple(g[0] for g in j)
            assert value in (-1,0)
            if pair in long: assert value==0
        elif role=='x': assert value in (2,4)
        elif role=='sx': assert value in (0,1)
        else: assert value==net[role]
print("Long-index cancellation in all 64 formal status patterns: OK")


# The assignment test works with exponents in thousandths. Generate visible R
# labels from all five *unmerged* slots, then recover the possible xi positions
# independently, using the interval of possible hidden splits. Ties in the
# exponents represent different prime slots.
def assignments(x, a, step=1):
    """Feasible positions i for xi=a[i] on this lattice."""
    result = set()
    for i, xi in enumerate(a):
        y1, y2 = a[:i] + a[i+1:]
        if not (224 < x < 310 and 549 < y1 < 664 and 549 < y2 < 664):
            continue
        # The upper bound for any small constituent, inclusive.
        top = min(309, 887 - max(y1, y2))
        if x > top or x + xi >= 844:
            continue
        lo = max(225, xi - top)
        hi = min(top, xi - 225)
        if ((lo + step - 1)//step)*step <= hi:
            result.add(i)
    return result

def omit(x, a):
    return x + max(a) <= 844

# Independent cases. In the last two cases the two different roles of
# equality at .844 are decisive. Reordering must preserve the answer.
cases = [
    (248, (578,584,590), {0,1,2}, True),
    (259, (571,578,592), {0,1}, False),
    (266, (532,594,608), {0}, False),
    (266, (515,556,663), set(), False),
    (262, (577,579,582), {0,1}, True),
    (266, (577,578,579), {0}, False),
]
for x, a, expected_indices, omit_mark in cases:
    assert x + sum(a) == 2000
    for order in permutations(range(3)):
        cur = tuple(a[i] for i in order)
        expected_set = {i for i in range(3) if order[i] in expected_indices}
        assert assignments(x, cur) == expected_set, (x, cur, expected_set)
        assert omit(x, cur) == omit_mark, (x, cur, omit_mark)

def check_lattice(total):
    # Full enumeration on the .002 grid. Work with an unordered hidden pair
    # and an unordered pair of medium slots. The surviving x is distinguished.
    from collections import defaultdict
    direct = defaultdict(set)
    splits = 0
    for x in range(226, 310, 2):
        for u in range(226, 310, 2):
            for v in range(u, 310, 2):
                if x + u + v >= 844:
                    break
                ysum = total - x - u - v
                for y1 in range(550, min(664, ysum//2 + 1), 2):
                    y2 = ysum - y1
                    if y2 >= 664 or max(x, u, v) + y2 >= 888:
                        continue
                    a = tuple(sorted((u+v, y1, y2)))
                    direct[x, a].update(i for i in range(3) if a[i] == u+v)
                    splits += 1

    counts = Counter()
    edge = Counter()
    for (x, a), indices in direct.items():
        assert assignments(x, a, 2) == indices, (x, a, indices)
        assert all(x + a[i] < 844 for i in indices)
        # Compute the actual e_j terms by inversion on all divisor subsets.
        # The short divisors are the empty set, four singles, and x with
        # any of the other primes. The xi designation is unknown here.
        exps = (x, *a)
        sums = [sum(exps[i] for i in range(4) if d >> i & 1) for d in range(16)]
        ds = [d for d, s in enumerate(sums) if s < 1000]
        charges = {j: sum((-1)**((d ^ j).bit_count()) for d in ds if d & j == j)
                   for j in ds}
        nonzero = {j: w for j, w in charges.items() if w}
        assert nonzero == {1:-2, 3:1, 5:1, 9:1}
        long_terms = {j:w for j,w in nonzero.items() if sums[j] > 844}
        removed = omit(x, a)
        assert removed == (not long_terms)
        if not removed:
            assert len(indices) <= 2
        counts[len(indices), removed] += 1
        if x + max(a) == 844:
            edge["equality"] += 1
        if x + max(a) > 844:
            edge["above"] += 1
    for case in [(1,False), (2,False), (3,True)]:
        assert counts[case] > 0
    assert min(edge["equality"], edge["above"]) > 0
    print(f"Total exponent {total}/1000: {splits} splits, {len(direct)} visible labels, "
          f"{edge['equality']} on the omission boundary, {edge['above']} kept.")
    return splits, len(direct), edge["equality"], edge["above"]

lattice = [check_lattice(t) for t in (2000, 2002)]
assert lattice == [(45150,7337,109,6700), (39200,6645,90,6133)]
print("Assignment and boundary checks passed, including 36 permuted cases.")

# log(z) = 2 sum t^(2j+1)/(2j+1), t=(z-1)/(z+1).
# Use a geometric upper remainder. No floats in any test.
def log_bounds(z,n=14):
    t=(z-1)/(z+1)
    assert 0<=t<1
    lo=sum(2*t**(2*j+1)/(2*j+1) for j in range(n))
    return lo,lo+2*t**(2*n+1)/((2*n+1)*(1-t*t))

c1lo,c1hi=log_bounds(F(310,224))
halflo,halfhi=log_bounds(F(310,268))
k=F(310,268)**2
c2lo,c2hi=log_bounds(k)
assert F('.32492624')<c1lo<c1hi<F('.32492625')
assert F('.29117063')<c2lo<c2hi<F('.29117064')<c1lo
assert F('.43675595')<3*halflo<3*halfhi<F('.43675596')
assert 2*halflo<=c2hi and c2lo<=2*halfhi
assert 2-F('.844')-F('.888')==F('.268')
assert F('.549')-F('.310')==F('.239')
p,q=F('.326'),F('.20')
assert c1hi<p and log_bounds(F(664,549))[1]<q
s_caps=[p*(p+q),2*log_bounds(F(310,239))[1]*(p+q)]
assert max(s_caps)<F('.275')<c2lo
limits=[8*p**3*q/6,4*p*p*q,2*(2*p**3/3+2*p*p*q),
        4*p*q,F('1.328')*q,2*max(p*p,p*q)]
assert max(limits)<F('.266')<c2lo
show("Three-assignment supremum (upper)",3*halfhi)
show("c1 (upper)",c1hi)
show("c2 (upper)",c2hi)
show("S label cap",max(s_caps))
show("Max. short ratio majorant",max(limits))

# Check the limiting configuration by exact lower and upper endpoints.
for n in (4,6,9):
    eps=F(1,10**n)
    small=F('.266')-3*eps
    other=F('.578')+eps
    assert small+3*other==2 and small+other<F('.844')
    a,b=F('.268')+2*eps,F('.310')-eps
    assert a+b==other and b+other==F('.888')
    assert F('.224')<a<b<F('.310')
    val=3*log_bounds(b/a)[0]
    assert 0<3*halfhi-val<40*eps

# Jacobian and integrated trimming loss. Coordinate order a,d,t.
mat=[(F(-1,2),-1,-1),(F(-1,2),1,1),(F(1,2),1,0)]
def det(r,s,t):
    return sum(r[i]*(s[(i+1)%3]*t[(i+2)%3]-s[(i+2)%3]*t[(i+1)%3])
               for i in range(3))
assert abs(det(*mat))==1
assert F('.888')-F('.578')==F('.310')
assert F('.844')-F('.310')==F('.534')
assert F('.534')-F('.310')==F('.224')
assert 3*2*2==12
h=F('.310')-F('.224')*k
assert 0<h<F('.011')
# For positive-part integration set a/2, (1+2k)d, kt as the simplex axes.
positive_integral=2*h**4/(factorial(4)*(1+2*k)*k)
loss=positive_integral/((F('.224')*k)**2*(F('.534')-h)*(F('.578')-h/(1+2*k))**2)
assert loss<F('.00000001221')
assert 8*lower>F('.00029321')
assert 8*(lower-loss)>F('.00029311')>F('.00029310')
assert F('.00029310')/c2hi>F('.0010066')
show("Integrated loss bound",loss)
show("8T before smooth trimming (lower)",8*lower)
show("8T after weight cap, before smoothing",8*(lower-loss))
show("Outside floor for exact correction",F('.00029310')/c2hi)
assert F(".00029321") - c1hi*F(".000002") > F(".00029256")
assert F(".0010066") - F(".000002") == F(".0010046")
assert F(".00029321") > 7*F(".00004") and F(".0010066") > 25*F(".00004")

# Extra ranges in the product lemma and the two-prime comparison.
assert F(".001")*1000==1 and F("1.1118")-F(1,3)>F(".77")
assert 2*F(".77")>1+2*F(".1")
assert 10*(F("1.1118")-1)>1
assert F("1.1118")-1-(1-F(".45"))/5==F(".0018")
assert F(".9118")/5-F(".4")*F(".45")>0
assert F(".2")*5==1 and F(".25")*4==1
assert 2*F(".3325")>F(".664") and F(".3325")<F(1,3)
assert 2*F(1,3)>F(".664") and F(".549")-3*F(".001")>F(".545")
assert F("1.1119")-3*F(".001")>F("1.108")
assert F(".5")-F(".545")<0 and 1-F("1.108")<0
assert F("1.1119")>F("1.1118")
# Powers and switch margins for the two-polynomial estimate.
u=F("1.1118")
xi=u-F(10,9)
b=F(5,18)+xi/2
rho=F(2,3)
margins = [xi, (u-F(1,4))/5-F(3,10)*F(5,9), xi/10,
           4*b/5+u/5-F(1,3)-rho/6, b/5+4*u/5-F(5,6)-rho/6,
           2*F("1.156")-F(30,13)*F("1.0005")]
assert min(margins)>0
show("Minimum of indicated switch margins", min(margins))
assert F("1.112") > u and F(".325")-F(".5")+F(".0015") < -F(".16")
print("All finite checks passed.")

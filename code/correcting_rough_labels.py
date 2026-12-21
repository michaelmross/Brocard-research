"""Checks for Correcting the Remaining Rough Labels.  Python 3.9+, no packages.
Run: python correcting_rough_labels.py
The original cell checks use artificial cutoffs to exercise a regime beyond feasible P.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt, prod

def constants():
    c, a, sigma = F(16,100), F(325,1000), F(1,20000)
    z, ell = F(1,3)-sigma, 1-sigma
    b = 1-a/2
    assert a+2*sigma < z and b+z-ell < F(171,1000)
    assert a/2-2*sigma > c and (1-b)/2 == F(13,160)
    assert 2*c/(c-2*sigma) < F(2002,1000)
    grid = [c+F(i,200) for i in range(34)]
    assert grid[-1] == a
    C = sigma**2/c*sum(2*(1/l-1/u)/(F(333,1000)-u)
                         for l,u in zip(grid,grid[1:]))
    first = (F(568,1000)/c)**2*sigma**2/2*(1/c-1/F(171,1000))
    second = (F(568,1000)/c)**2*sigma**2*F(3,2)*(1/c-1/a)
    assert first+second < F(157,10**9)
    assert F(3002,1000)*C < F(45,10**7)
    assert second < F(151,10**9) and F(2002,1000)*C < F(3,10**6)
    print("Previous pointwise coefficients",float(F(3002,1000)*C),float(F(2002,1000)*C))
    print("Previous density coefficients  ",float(first+second),float(second))

    B = 2**32
    lo = F(int(B*F(17,100)),B)
    x,y = lo+F(1,3*B),lo+F(2,3*B)
    p,q = F(547,1000), F(551,1000)
    r = 2-x-y-p-q
    assert F(16999,100000)<lo<lo+F(1,B)<F(17001,100000)
    assert abs(r-F(562,1000)) < F(1,10000)
    assert int(B*x)==int(B*y) and int(B*y)/F(B)<x<y
    assert 2*F(17001,100000)+F(5621,10000)<F(903,1000)
    assert 2*F(16999,100000)>z and F(5469,10000)*2>ell
    assert F(1,B)**2*F(2,10000)**2/c**5 < F(1,10**20)
    admissible = []
    for choice in product([0,1,2],repeat=5):
        e = [x,y,p,q,r]
        m,n = [sum(t for t,i in zip(e,choice) if i==j) for j in (1,2)]
        if m<=z and n<=ell:
            assert m+n < F(903,1000)
            admissible.append(tuple(i for i,u in enumerate(choice) if u))
    assert len(set(admissible))==16 and max(map(len,admissible))==3
    assert (1-2+1)+(1-2)*(-3)==3
    print("Same-bin witness: 16 admissible divisors, old value 3, target 0")
    for d in range(1,13):
        signs = [1 if j%3 else -1 for j in range(d)]
        mass = 0
        col = [0]*d
        for eps in product((-1,1),repeat=d):
            Z = sum(u*v for u,v in zip(eps,signs))
            mass += abs(Z)
            for j in range(d):
                col[j] += eps[j]*((Z>0)-(Z<0))
        assert all(d*col[j]==signs[j]*mass for j in range(d))
        assert 2*mass**2 >= d*4**d
    print("Random-sign identity checked through column degree 12")

def log_bounds(x):
    t=(x-1)/(x+1)
    assert 0<t<1
    a=sum(2*t**j/j for j in range(1,42,2))
    return a, a+2*t**43/(43*(1-t*t))

def one_product():
    lower, nu = log_bounds(F(325,316))
    g = log_bounds(F(845,505))[1]/F('1.35')
    assert nu*g < F('2.56')*F('.006')/(2*F('.845')**2)
    assert lower**2*F('.322')/(4*F('.684')**2)>F('.000135')
    assert F('1.684')*F('.015')/(2*F('.83')**2)<F('.019')
    assert F('1.17')*nu/F('.83')<F('.04')
    assert F('1.368')*g<F('.523')
    assert F('1.495')*nu**2/(2*F('.505'))<F('.0012')
    ratio=F('1.5')/F('.9999')
    assert 2+2*ratio<F('5.001') and 1+2*ratio<F('4.001')
    assert (1+ratio)*F('.04') < F('.101')
    loss=F('5.001')*F('2.56')/2
    assert max(1,loss,loss*F('.019'),F('.523'),
               loss*F('.101')+F('4.001')*F('.0012'))<F('6.41')
    assert F('6.41')*F('.000041')<2*F('.9999')*F('.000135')
    print("One-product obstruction: all incidence ratios checked")

def interval_factors(P):
    first = P*P+1
    rem = list(range(first,(P+2)**2))
    out = [[] for _ in rem]
    mark = bytearray(P+2)
    for p in range(2,P+2):
        if mark[p]:
            continue
        for j in range(p*p,P+2,p):
            mark[j] = 1
        for j in range((-first)%p,len(rem),p):
            out[j].append(p)
            while rem[j]%p==0:
                rem[j] //= p
    for j,k in enumerate(rem):
        yield first+j, out[j]+([k] if k>1 else [])

def subsets(xs):
    for i in range(len(xs)+1):
        yield from combinations(xs,i)

def trial(P,A,threshold):
    # A replaces P^.325. Middle primes stop at 3A. T is rounded down.
    # The limits force T>H and prove all initial terms splittable.
    H = 4*P+3
    V = P//5
    T = (P*P+H)//V
    U = (A*T+V-1)//V
    assert T>H and A<U and T*A<=V*U
    out = Counter()
    ledger = defaultdict(list)
    def legal(s):
        q = prod(s)
        return [(m,q//m) for f in subsets(s) if (m:=prod(f))<=U and q//m<=V]
    for h,fac in interval_factors(P):
        out['labels'] += 1
        small = [p for p in fac if p<=A]
        big = [p for p in fac if p>A]
        bases = [()] + [(p,) for p in big if p<=V]
        bases += [(p,q) for p,q in combinations(big,2) if p<=3*A and p*q<=V]
        v = min(small, default=0)
        old = initial = paired_old = paired_new = extra = correction = 0
        for base in bases:
            for d in subsets(small):
                J = prod(base)*prod(d)
                if J>T:
                    continue
                sign = (-1)**(len(base)+len(d))
                out['initial'] += 1
                # Compare the greedy split and a full scan of all split masks.
                m0 = 1
                for p in reversed(d):
                    if m0*p>U:
                        break
                    m0 *= p
                masks = []
                for r in subsets(d):
                    m = prod(r)
                    t = [p for p in d if p not in r]
                    if m>U or J//m>V:
                        continue
                    if t and (m*max(t)<=U or min(r,default=10**30)<=max(t)):
                        continue
                    masks.append(m)
                assert masks==[m0] and (m0,J//m0) in legal(d+base)
                initial += sign
                if J<=H:
                    old += sign
                if not v or v in d:
                    continue
                Q = v*J
                spl = legal((v,)+d+base)
                if J<=H<Q:
                    if spl:
                        old -= sign
                    else:
                        paired_old += sign
                if Q<=T:
                    assert spl
                    continue
                k = h//Q
                assert Q*k==h and k<=V
                candidates = [(m,n) for m,n in spl if max(n,k)>=threshold]
                if candidates:
                    m,n = min(candidates)
                    nn = max(n,k)
                    assert m*nn>=Q>H and nn<=V and h%(m*nn)==0
                    assert (P*P)//(m*nn)+1 == h//(m*nn) == (P*P+H)//(m*nn)
                    if P==1009 and threshold==181 and h==1018164 and Q==5474:
                        assert (J,v,m,n,k,m*nn)==(2737,2,34,161,186,6324)
                        out['worked_example']+=1
                    ledger[m,nn].append((h,Q,-sign))
                    correction -= sign
                    out['deletions'] += 1
                    out['swaps'] += int(k>n)
                else:
                    paired_new += sign
                    if J>H or spl:
                        extra += sign
                        out['first' if J<=H else 'second'] += 1
                    if threshold**2*A<=P*P:
                        assert J>V and d and all(v<r and r*V<Q for r in d)
        if v:
            assert old==paired_old and initial+correction==paired_new
            assert initial+correction-old==extra
            if threshold==1 and prod(small)<=U:
                assert initial+correction==old==0
        else:
            assert initial==old and correction==0
        out['absolute_difference'] += abs(initial+correction-old)
    for (m,n), charges in ledger.items():
        assert len(charges)<=2 and len({h for h,Q,s in charges})==1
        assert all(Q in (m*n,h//n) for h,Q,s in charges)
    out['collisions'] = sum(len(cs)==2 for cs in ledger.values())
    print(P,A,U,V,T,threshold,dict(out))
    return out

def revised_bounds():
    a,c,sigma=F('.325'),F('.16'),F(1,20000)
    hi,om=F('.333'),F('.568')
    low=a/2-2*sigma
    q=2*sigma/c
    assert om/a+q/(a*(1-q))+q*q/(c*(1-q)) < F('1.75')
    bins=[]
    for i in range(33):
        l=c+F(i,200)
        u=l+F('.005')
        bins.append(2*sigma**2*(1/l-1/u)*om/((hi-u)*(l-2*sigma)))
    assert u==a and c/(c-2*sigma)<F('1.001')
    pt2=F('1.5')*F('1.001')*sum(bins)
    pt=pt2+sum(bins[:3])/2
    assert pt2<F('8.1e-7') and pt<F('8.4e-7')
    factor=F('1.75')*om*sigma**2/4
    den2=factor*3*(low**-2-a**-2)
    den=den2+factor*(low**-2-F('.171')**-2)
    assert den2<F('5.4e-8') and den<F('5.6e-8')
    print('Section 8, pointwise and density',float(pt),float(den))
    print('Section 9, exact on R <= U',float(pt2),float(den2))
    for w in [F('.84'),F('.85'),F('.852')]:
        b=2-2*w
        g=2-w-a
        tau=1-sigma-w
        t=1-w-2*sigma
        delta=a-b
        rmin=2*g-w-a
        assert 0<t<tau and t<c and 2*t+sigma<a and 2-t-1-sigma>w
        assert t+4*sigma<a and 1-4*sigma>w
        assert b+g>1+sigma and 3*b>w and b>1+3*sigma-g
        assert 1-sigma-a>2*a and (hi-t)/2<t
        assert w/2+w-b < 1-sigma and 2*b+g-a>1
        assert w-g+a+w-b<=F('.91') and 2*b+rmin>1 and w-g+a<min(rmin,g-a)
        if w==F('.84'):
            assert (1-w)/2==F('.08')
            step=F(1,10000)
            near=far=0
            for j in range(1599,3250):
                l=j*step
                u=l+step
                near+=step*4*sigma/((hi-u)*l*(l-2*sigma))
                far+=step*max(0,u-2*t)/(l*t)*(1/(hi-u)+1/(hi-a+t))
            assert 1599*step==t and u==a
            split=2*sigma*om/t*(near+2*far)
            level=F('.999')-(3*a-b)
            assert 0<level/2<rmin
            five=2/level*3*delta**3/(6*b**3)
            assert split<F('2.41e-5') and five<F('1.11e-5')
            total=split+five+F('1.5e-6')
            assert total<F('3.7e-5')
        else:
            split=4*sigma*om**2*(2*sigma/(3*t**3)+(a-2*t)**2/(4*t**4))
            five=delta**4/(12*b**3*rmin**2)
            total=split+five+F('1e-7')
            if w==F('.85'):
                assert (1-w)/2==F('.075')
                assert split<F('2.10e-5') and five<F('5.35e-6')
                assert total<F('2.7e-5')
            else:
                assert (1-w)/2==F('.074')
                assert split<F('2.941e-5') and five<F('1.034e-5')
                assert total<F('3.99e-5')
        print('Sections 14-19, w =',float(w),'split, five, total with Q0:',float(split),float(five),float(total))

def root_floor(P,exp):
    # Integral power comparisons certify every cutoff, even V.
    a,b=exp.numerator,exp.denominator
    v=P**a
    u=int(P**float(exp))
    assert u**b<=v<(u+1)**b
    return u

def all_divisors(h,fac):
    divs=[1]
    for p in fac:
        before=list(divs)
        while h%p==0:
            divs.extend([p*j for j in before])
            before=[p*j for j in before]
            h//=p
    assert h==1
    return sorted(divs)

def private_positions(P,w):
    # Finite test of the correction in Section 14, with natural cutoffs.
    # T need not exceed H here. No estimate outside the corrected set is tested.
    a=F('.325')
    H=4*P+3
    U=root_floor(P,F(1,3)-F(1,20000))
    V=root_floor(P,1-F(1,20000))
    A=root_floor(P,a)
    D=root_floor(P,w)
    B=root_floor(P,2-2*w)+1
    G=root_floor(P,2-w-a)+1
    mid=root_floor(P,F('.45'))
    # P is prime in these trials, so the B and G endpoints are nonintegral.
    assert all(P%j for j in range(2,isqrt(P)+1))
    T=int((P**2+H)/P**.99995)
    assert T**20000*P**19999 <= (P**2+H)**20000 < (T+1)**20000*P**19999
    ledger={}
    required={}
    labels=changed=nonunit=0
    for h,fac in interval_factors(P):
        divs=all_divisors(h,fac)
        positions=[(m,n) for n in divs if D<n<=V
                   for m in divs if 1<m<=A and m*n>H and h%(m*n)==0]
        if not positions:
            continue
        labels+=1
        m,n=max(positions,key=lambda u:(u[1],u[0]))
        assert m<=U and (m,n) not in ledger
        v=fac[0]
        initial=target=extra=0
        small=[p for p in fac if p<=A]
        for sub in subsets(fac):
            J=prod(sub)
            mu=(-1)**len(sub)
            big=[p for p in sub if p>A]
            ok=prod(big)<=V and (len(big)<=1 or (len(big)==2 and min(big)<=mid))
            if ok and J<=T:
                initial+=mu
            if ok and J<=H:
                Q=v*J
                deleted=(small and v not in sub and Q>H and
                         any(m0<=U and Q//m0<=V and Q%m0==0 for m0 in divs))
                if not deleted:
                    target+=mu
            if J<=D and prod(p for p in sub if p>=B)>=G:
                extra-=mu*sum(h%(p*J)==0 for p in small if p>=B)
        value=target-initial-extra
        required[h]=value
        changed+=bool(value)
        nonunit+=abs(value)>1
        ledger[m,n]=value
    seen=Counter()
    for (m,n),value in ledger.items():
        q=m*n
        for h in range((P*P//q+1)*q,P*P+H+1,q):
            assert h//m==n*(h//q)
            seen[h]+=value
    assert dict(seen)==required and labels==len(ledger) and changed>0
    print('Section 14',P,float(w),'labels, nonzero, magnitude >1:',labels,changed,nonunit)
    return labels,changed,nonunit

if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Please run with assertions enabled (omit -O).")
    constants()
    one_product()
    revised_bounds()
    for P in (1009,5003,10007):
        for w in (F(".84"),F(".85"),F(".852")):
            private_positions(P,w)
    totals = Counter()
    for P,A in [(1009,31),(5003,43),(10007,47)]:
        for cut in (1,isqrt(P*P//A)):
            totals += trial(P,A,cut)
    print("Totals",dict(totals))
    assert totals['labels']==128170 and totals['deletions']==9263
    assert totals['swaps']==4252 and totals['collisions']==1356
    assert totals["first"]>0 and totals["second"]>0
    assert totals["worked_example"]==1
    print("All checks passed.")

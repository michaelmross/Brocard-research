"""Checks for Stronger Row Bounds and Exact Changes of Weight.
Standard Python 3.9 or later. Run without -O. No external dependencies.
The analytic theorems underlying the inequalities are inputs.
"""
from math import lcm
R = [(1095,1100,260,210,235),(1100,1105,265,215,230),(1105,1110,333,270,320),(1110,1112,340,275,290),(1112,1120,340,0,0),(1120,1130,347,0,0),(1130,1140,357,0,0),(1140,1155,360,0,0)]
D=10**6
H=10*lcm(*range(1,9))*3
def lower(r,z):
    # r,z integers in units 1/D. Output 2*lambda in units 1/(D*H).
    out=0
    for j in range(1,9):
        # rho=z, length of jth power s.
        s=j*r
        # mean, Huxley, GM
        w=max(30*(z-max(0,D-s)),
              min(30*z,10*(z-D+2*s)),
              min(30*z,15*z+6*s,15*(z-D)+24*s))
        out=max(out,w*(H//(30*j)))
    return out
def cert(u,a,b,l,h):
    # r in [a,b], rho in [l,h], u' >= u. Monotonicity gives enclosure.
    if lower(a,l)+lower(u-b,l)>h*H:
        return 1
    if lower(a,l)+lower(u-a,l)<=l*H:
        raise Exception('point',u,a,l)
    if b-a<=1 and h-l<=1:
        raise Exception('inconclusive',u,a,b,l,h)
    if b-a>=h-l:
        c=(a+b)//2
        return cert(u,a,c,l,h)+cert(u,c,b,l,h)
    c=(l+h)//2
    return cert(u,a,b,l,c)+cert(u,a,b,c,h)
def large_values():
    for u,v,g,a,b in R:
        for c,d in ([(125,a),(b,g)] if a else [(125,g)]):
            print(u,c,d,cert(u*1000,c*1000,d*1000,D//10,D))
from fractions import Fraction as Q
def ln(x):
    # lower bound to log and upper, x >= 1
    z=(x-1)/(x+1)
    assert 0<=z<1
    l=sum(2*z**j/j for j in range(1,51,2))
    return l,l+2*z**51/(51*(1-z*z))
def caps():
    lo,w,w2=Q('.56'),Q('.5645'),Q('.5672')
    assert (1+ln(Q(2))[1])/3<w
    assert w2*ln(1/w2)[1]<w2*w2 # omega constant
    assert (1+ln(Q('1.25'))[1])/Q('2.25')<Q('.544')
    assert (1+ln(Q('1.5'))[1])/Q('2.5')<Q('.563')
    assert (1+ln(Q('1.25'))[0])/Q('2.25')>Q('.543')
    assert (1+ln(Q('1.5'))[0])/Q('2.5')>lo
    assert 1+ln(Q(2))[0]-3*lo>(Q('.06')+2*Q('.017'))/8
    assert Q('.544')+Q('.563')+2*w2<4*w
    # As s>=5, e^{-gamma} F(s) <= e^{-gamma} F(5).
    # f(x)=log(1+x)/(2+x) on [0,2], |f''| <= 2.
    v=Q(2,100)
    z=sum(v*ln(1+(j+Q(1,2))*v)[1]/(2+(j+Q(1,2))*v) for j in range(100))
    upper=Q(2,5)*(1+z+4*v**2/24)
    print("Sieve residual upper bound",float(8*(upper-lo)))
    assert 8*(upper-lo)<Q('.021')
    assert Q(30,13)*Q('1.0005') < 2*Q('1.155')
    assert Q('1.095')-Q('.3751')>5*Q('.125')
    # right-hand endpoints for C(u), integrand denominator u*(2-u)
    # is decreasing, so unit mass uses the left endpoint.
    cap=cap_hi=Q(0)
    for i in range(10000,15500):
        u,U=Q(i,10000),Q(i+1,10000)
        C=2/(Q('1.37')*(U-Q(2,3)))
        if i>=11550:
            h=w if i>=13500 else w2
            a=(C-h/Q('.45'))*u
        elif i>=10950:
            row=next(t for t in R if 10*t[0]<=i<10*t[1])
            _,_,g,l,h=row
            Z=w*1000/g+Q('.021')+(w2*(Q(1000,l)-Q(1000,h)) if l else 0)
            a=C/Z-1
        else:
            a=C*(u-Q('.3751'))/2-1
        assert a>0
        if 12000<=i<13000:
            assert a>=1
        cap_hi+=min(a,1)/(10000*U*(2-U))
        cap+=min(a,1)/(10000*u*(2-u))
    print('capacity lower bound', float(cap))
    assert Q('.5023')<cap<cap_hi<Q('.5024')
    print('capacity upper bound',float(cap_hi))
    assert ln(Q(26,21))[0]/(4*cap_hi)>Q('.1062')
    # Original increment in (0.45,0.46], with original scaling >0.98
    assert Q('.56')/Q('.45')+Q('.98')*Q('.94')/Q('1.55')-2/(Q('1.37')*(Q(4,3)-Q('.46')))>Q('.15')
    assert Q('.15')*ln(Q(46,45))[0]>Q('.0032')

from math import factorial,comb

def exact():
    a,d,sigma=Q('.325'),Q('.45'),Q(1,20000)
    glue=sigma*Q('.568')**2/(Q('.166')*Q('.008'))
    assert a+Q('.008')+2*sigma<Q(1,3)
    assert 2*Q('.166')<Q(1,3)-sigma
    trans=(sigma/(1-sigma)+ln(d/a)[1]*sigma/(1-d-sigma))/a
    def f(t):
        return ln(1/(1-t))[1]/(t*(2-t))
    three=(d-a)*(f(d)+f(a))
    four=ln(d/a)[1]*Q('.005')/(2*d*d*Q('.55'))+(1-3*a)**3/(36*a**3)
    more=Q(0)
    for k in (5,6):
        for h in range(k):
            j=k-h
            cost=max(abs(1-k+j*(j-1)//2),abs(1-k+j*(j-1)//2+h*j))
            volume=sum((-1)**i*comb(j,i)*max(0,2-h*d-j*a-i*(d-a))**(k-1) for i in range(j+1))
            more+=cost*volume/(factorial(k-1)*factorial(h)*factorial(j)*d**h*a**j)
    cost=glue+trans+three+four+more
    print('Exact test costs',list(map(float,[glue,trans,three,four,more,cost])))
    assert cost<Q('.226')
    # Upper Darboux sum for unordered triples, log decreases and t(2-t) is concave.
    trip=Q(0)
    for i in range(450,1100):
        t,b=Q(i,1000),Q(i+1,1000)
        trip+=ln((2-t-d)/d)[1]/(3000*min(t*(2-t),b*(2-b)))
    quad=(2-4*d)**3/(6*24*d**4)
    outer=Q(".005")/(2*Q(".55")**2*Q("1.1"))
    balance=Q(1,2)-2*trip-3*quad+outer
    print('S minus prime row lower bound',float(balance),'prime margin',float(balance-cost))
    assert balance>Q('.246') and balance-cost>Q('.020')
    # Integrate J_b by monotone boxes on each side of 0.775
    def switches(b):
        low=high=Q(0)
        for i in range(1550-b,800):
            t,T=Q(i,1000),Q(i+1,1000)
            lower=lambda v:max(v,Q('1.55')-v)
            l=min(lower(t),lower(T))
            m=max(lower(t),lower(T))
            top=Q(b,1000)
            # 1/(t v (2-t-v)) bounded by endpoint products
            low+=(top-m)/(1000*T*top*(2-t-l))
            high+=(top-l)/(1000*t*l*(2-T-top))
        return low,high
    j,k=switches(840),switches(800)
    print('Switch bounds',*[tuple(map(float,z)) for z in (j,k)])
    assert j[0]>Q('.0118') and j[1]<Q('.0146')
    assert j[0]+k[0]>Q('.014')
def parity():
    # Monotone lower bounds on both large-value functions. Section 17.
    count=cert(1155000,150000,500000,D//10,D)
    count2=cert(1166000,500000,500000,D//10,D)
    print('One adaptive variable, certified subinterval counts:',count,count2)
    assert Q(2)*Q('1.155')-Q(30,13)*Q('1.0005')==Q(3,2600)
    assert Q('1.156')-2*Q('.0001')>Q('1.155')
    # Use fixed-point versions of ln for the lower sum in Section 14.
    # Each term of 2 sum z^j /j is rounded down. The positive tail is
    # rounded up and the additional 25 units allow for the 25 floors.
    F=10**14
    def logbox(x):
        assert x>=1
        t=(x-1)/(x+1)
        a,b=t.numerator,t.denominator
        i,k=a,b
        s=0
        for j in range(1,51,2):
            s+=2*F*i//(j*k)
            i*=a*a
            k*=b*b
        num=2*F*i*b*b
        den=51*k*(b*b-a*a)
        return Q(s,F),Q(s+25+(num+den-1)//den,F)
    assert logbox(Q(2))[0]>Q('.69')
    l=Q(19999,20000)
    d=Q('.45')
    mesh=80
    step=Q('.125')/mesh
    price=0
    for i in range(mesh):
        a=Q('.20')+i*step
        b=a+step
        dt=(l-(1-a))/mesh
        for j in range(mesh):
            c=1-a+j*dt
            f=c+dt
            U=2-a-c
            x=U/a-1
            assert 1<=x<=4
            rho=max(0,1-logbox(x)[1]+Q('.115')*max(0,min(1,x-2))**2)
            weight=1+logbox((c-b)/b)[0]-logbox(max(Q(1),(f-d)/d))[1]
            assert weight>0
            price+=int(10**12*step*dt*rho*weight/(b*f*U))
    price=Q(price,10**12)
    print('Lower bound for the signed response in the restricted sector:',float(price))
    assert price>Q('.0603')

def crossing_audit():
    # Compare the two coefficients of (w(n)-1) for every label.
    # Artificially rounded parameters are avoided by integer power tests.
    def floor_root(P,p,q):
        x=int(P**(p/q))
        while (x+1)**q<=P**p: x+=1
        while x**q>P**p: x-=1
        return x
    from math import prod
    def factors(n):
        result=[]
        t=2
        while t*t<=n:
            if n%t==0:
                result.append(t)
                while n%t==0: n//=t
            t+=1
        if n>1: result.append(n)
        return result
    labels=terms=nonzero=0
    for P in range(9,302,2):
        a,d= floor_root(P,13,40),floor_root(P,9,20)
        # z and ell differ from 1/3 and 1 by 1/20000.
        # Check the lower endpoints exactly. The next integer is excluded
        # since its cube is >= P, or since it is P, respectively.
        z=floor_root(P-1,1,3)
        ell=P-1
        assert z**60000<=P**19997 and ell**20000<=P**19999
        H=4*P+3
        def admissible(x):
            return any(x%i==0 and x//i<=ell for i in range(1,z+1))
        def allowed(J,pr):
            top=[s for s in pr if s>a]
            return len(top)<=2 and sum(s>d for s in top)<=1 and prod(top)<=ell
        for n in range(P*P+1,P*P+H+1):
            labels+=1
            f=factors(n)
            rows=[(1,())]
            for p in f:
                rows += [(h*p,r+(p,)) for h,r in rows]
            v=f[0]
            direct=prefix=0
            for R,r in rows:
                if R<=H:
                    if (v<=a and v not in r and v*R>H
                            and allowed(R,r) and admissible(v*R)):
                        direct+=(-1)**len(r)
                    continue
                J=1
                for i in range(len(r)-1,-1,-1):
                    if J*r[i]>H: break
                    J*=r[i]
                if r[i]<=a and allowed(J,r[i+1:]) and admissible(J*r[i]):
                    prefix-=(-1)**len(r)
                    terms+=1
            assert direct==prefix,(P,n,direct,prefix)
            nonzero+=int(direct!=0)
    print('Crossing audit: labels, expanded terms, nonzero coefficients:',labels,terms,nonzero)
    assert terms>nonzero>0

def finite(P):
    # Enumerate p,q,r in the designated bands and match labels in two bins.
    # q is discarded, p and r survive. All endpoints use integer comparisons.
    from math import isqrt
    from collections import Counter,defaultdict
    def root(a):
        x=int(P**(a/100))
        while (x+1)**100<=P**a: x+=1
        while x**100>P**a: x-=1
        return x
    def icbrt(n):
        x=int(n**(1/3))
        while (x+1)**3<=n: x+=1
        while x**3>n: x-=1
        return x
    assert P%2 and P>=9
    H=4*P+3
    lo=P*P+1
    hi=lo+H-1
    def sieve(n):
        flag=bytearray([1])*(n+1)
        flag[:2]=bytes(2)
        for p in range(2,isqrt(n)+1):
            if flag[p]: flag[p*p::p]=bytes((n-p*p)//p+1)
        return flag
    flags=sieve(P)
    primes=[i for i in range(2,P+1) if flags[i]]
    def prime_segment(a,b):
        assert a>P
        f=bytearray([1])*(b-a+1)
        for p in primes:
            if p*p>b: break
            start=(-a)%p
            if start<len(f): f[start::p]=bytes((len(f)-1-start)//p+1)
        return [a+j for j,x in enumerate(f) if x]
    y,m,b,c,d=map(root,[45,36,70,80,84])
    es=[p for p in primes if b<p<=c]
    qs=[q for q in primes if m<q<=y]
    def slot(n):
        return 2*(n-lo)//H
    pool=defaultdict(list)
    for n in prime_segment(lo,hi): pool[1,slot(n)].append(n)
    triples=[]
    for q in qs:
        for p in es:
            a=p*q
            for r in range(max(p+1,(lo+a-1)//a),min(d,hi//a)+1):
                if flags[r]: triples.append((p,q,r))
    for p in set(x for triple in triples for x in triple):
        for big in prime_segment((lo+p-1)//p,hi//p):
            pool[p,slot(big*p)].append(big)
    sorted_rows=Counter()
    changed=set()
    gap=used=observed_column=0
    eset=set(es)
    def in_composite_columns(col):
        # Called only for products of at least two factors. Find a row in E
        # directly by division of the cell endpoints, including for small P.
        if c*col<lo or col*(b+1)>hi: return False
        lower=max(b+1,(lo+col-1)//col)
        return any(a in eset for a in range(lower,min(c,hi//col)+1))
    for p,q,r in triples:
        n=p*q*r
        j=slot(n)
        if len(pool[1,j])<2 or any(not pool[x,j] for x in (p,q,r)): continue
        changes=[((p,q,r),-1),((pool[1,j].pop(),),-1),((pool[1,j].pop(),),-1)]
        for x in (p,q,r):
            changes.append(((x,pool[x,j].pop()),1))
        survivor=0
        for factors,sign in changes:
            divs=[1]
            for a in factors: divs += [v*a for v in divs]
            z=divs[-1]
            assert lo<=z<=hi and slot(z)==j and z not in changed
            assert min(factors)>icbrt(P)
            changed.add(z)
            for a in divs:
                if a<=P: sorted_rows[j,a]+=sign
                if a>1 and a not in factors and in_composite_columns(a):
                    observed_column+=sign
            if min(factors)>y:
                survivor+=sign
                assert len(factors)<=2
        assert survivor==0
        used+=1
        gap+=1+(r<=c)
    assert all(v==0 for v in sorted_rows.values())
    assert observed_column==-gap
    print('Root, candidates, switches, lost primes, column discrepancy:',P,len(triples),used,2*used,-gap)

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Run without -O so that assertions are checked")
    large_values()
    caps()
    exact()
    parity()
    crossing_audit()
    import sys
    for p in map(int,sys.argv[1:] or ['1019','100151']):
        finite(p)

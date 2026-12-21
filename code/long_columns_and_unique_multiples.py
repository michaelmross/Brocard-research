"""Finite checks for Long Columns and Unique Multiples, revision 3. Python 3.10+, no imports
outside the standard library. Run without -O. The lattice checks model distinct
prime factors by separate slots, even if two exponents coincide. They do not
verify any short-interval theorem or passage to a density limit.
"""
from fractions import Fraction as F
from itertools import product, combinations
from collections import Counter
from random import Random
import sys

if not __debug__:
    raise RuntimeError('Use Python without -O')
N = 20000
V, W, D, a = 19999, 20001, 16800, 6500
tau, low, row, g = V-D, 3198, 6400, 16700

def bounds():
    t, e, w = F(low,N), F(1,N), F(568,1000)
    split = 2*e*w*w*(2*e/(3*t**3)+(F(a,N)-2*t)**2/(4*t**4))
    five = 2*F(5,1000)**3*F(1,100)/(F(32,100)**3*F(51,100)*F(505,1000))
    triangle = (w/F(16,100))**2*e**2/2*(1/F(16,100)-1/F(a,N))
    assert triangle < F(5,10**8)
    assert split < F(6,10**7) and five < F(3,10**7)
    assert 2*split+five+triangle < F(16,10**7)
    print('Triangular bound %.12g, split %.12g, five %.12g' % (triangle,split,five))
    print('Combined %.12g' % (triangle+2*split+five))
    assert tau == 3199 and row == 2*N-2*D and g == 2*N-D-a
    assert 2*low+2 < a and low+W < 2*N-D
    assert 2*e < F(1,1000) and F(13,40)+F(1,250) < F(1,3)-e
    caps = {}
    for i,j in product((1,-1),repeat=2):
        caps[i,j]=max(abs(1+i*x+j*y+i*j*(x+y-2*x*y)) for x,y in product((0,1),repeat=2))
    assert sum(caps.values())==6
    for x,y in product([F(0)]+[F(1,j) for j in range(1,14)],repeat=2):
        weights = {(i,j):(1+i*x+j*y+i*j*(x+y-2*x*y))/4 for i,j in caps}
        assert sum(weights.values())==1
        assert sum(i*w for (i,j),w in weights.items())==x
        assert sum(j*w for (i,j),w in weights.items())==y
        assert all(4*abs(weights[k])<=caps[k] for k in caps)
    print('Four signs cost', F(sum(caps.values()),4))

def complex_certificate():
    # Scaled integers. The four columns are 00, 11, 10 and 01.
    from functools import lru_cache
    from math import isqrt
    S=10**14
    atoms=[
      (50346795163843, (26905434241233, 96312499751022), (26905434241233, 96312499751022), (57302907631006, 81953503750800), (42732150848138, -90409973365177), (99331693208805, -11541868318077), (99331693208805, -11541868318077)),
      (347686341790, (-77047714936252, -63746761667571), (-77047714936252, 63746761667571), (100000000000000, 0), (-100000000000000, 0), (64161458717691, 76702719738077), (64161458717691, -76702719738077)),
      (54771193969563, (28521541321604, -95846344117238), (89983718982521, 43622589538846), (80148049871463, -59802091115625), (94811381401785, 31793111780467), (41430908644126, 91013624303849), (81122521543374, -58473382820261)),
      (26904092272380, (54962291044691, -83541286578067), (54962291044691, 83541286578067), (100000000000000, 0), (100000000000000, 0), (60231011001969, 79826219462534), (60231011001969, -79826219462534))]
    target=[[1,1,1,1],[0,1,1,0],[0,1,0,1]]
    R=[[2*S**3*x for x in row] for row in target]
    cost=0
    for w,u,v,b0,b1,b2,b3 in atoms:
        assert w>0 and all(x*x+y*y<=(S+1)**2 for x,y in [u,v,b0,b1,b2,b3])
        cost+=w*(S+1)**2
        for rows,cols in [([(S,0),u,v],[b0,b1,b2,b3]),([(S,0),v,u],[b0,b1,b3,b2])]:
            for i,(x,y) in enumerate(rows):
                for j,(a,b) in enumerate(cols):
                    R[i][j]-=w*(x*a-y*b)
    extra=sum(max(map(abs,row)) for row in R)
    upper=F(2*cost+extra,2*S**3)
    assert upper<F('1.32369767748')
    a,b,c,d,e,f,g=[13849520830509,-14694712150769,8068205042190,43338912883275,17569536542258,2190770588045,29783285319042]
    # Columns of the dual matrix, scaled by 2*S.
    dual=[(2*a,b,b),(2*c,d,d),(2*e,f+g,f-g),(2*e,f-g,f+g)]
    assert sum(abs(y)+abs(z) for x,y,z in dual)<4*S
    pair=sum(dual[j][i]*target[i][j] for i in range(3) for j in range(4))
    assert pair==2*(a+c+d+2*e+f+g)
    @lru_cache(None)
    def xy(k,i,n):
        x,y=n*n-i*i,2*n*i
        for _ in range(k): x,y=-y,x
        return x,y,n*n+i*i
    @lru_cache(None)
    def corners(k,l,i,j,n):
        ux,uy,du=xy(k,i,n)
        vx,vy,dv=xy(l,j,n)
        den=du*dv
        ans=0
        for c,x,y in dual:
            re=c*den+x*dv*ux+y*du*vx
            im=x*dv*uy+y*du*vy
            ans+=isqrt(re*re+im*im)//(2*den)+1
        return ans
    lim=S+1000
    nodes=0
    def cert(k,l,i=0,j=0,n=1):
        nonlocal nodes
        nodes+=1
        m=max(corners(k,l,i+u,j+v,n) for u in (0,1) for v in (0,1))
        if m*n*n+S<=lim*n*n: return
        assert n<2**22
        for u,v in product((0,1),repeat=2):
            cert(k,l,2*i+u,2*j+v,2*n)
    for k,l in product(range(4),repeat=2):
        cert(k,l)
    lower=F(pair,2*lim)
    assert F('1.32369767746')<lower<upper
    print('Original complex coefficient cost',float(lower),float(upper),'nodes',nodes)
    for real in (True,False):
        # Functional on rows (1,z), applied to the two triangular columns.
        if real:
            assert max(abs(1-z)+abs(1+z) for z in (-1,1))==2
        else:
            # Cauchy with weights 1 and 2 bounds the square by
            # 3 * ( |1-z/2|^2 + |1+z|^2/2 ) = 27/4.
            assert 3*(F(5,4)+F(2,2))==F(27,4)
    assert 1+F(1,8)==F(9,8) and 1+F(1,64)==F(65,64)

def sharper_bounds():
    t=F(low,N)
    e=F(1,N)
    om=F('.568')
    t1=F(tau,N)
    b=F(row,N)
    top=F(a,N)
    delta=top-b
    assert delta==F('.005')
    assert F('.80')+top==F('1.125') and 2-F('1.125')>F('.84')
    assert 1+e-F(g,N)<b-2*e
    near=2*e**2*om**2/(3*t**3)
    far=2*e*om**2*(top-2*t)**2/(4*t**4)
    # Integrate over ordered small slots. The k>a tail is half of a
    # symmetric square integral with integrand (i+j-b-a)_+^2/4.
    all_volume=delta**4/(4*3*4)
    tail_volume=delta**4/(4*3*4*2)
    assert all_volume==2*tail_volume==delta**4/24/2
    marked=8*(all_volume-tail_volume)+4*tail_volume
    assert marked==delta**4/8
    coarse_five=marked/(b**3*F('.505')**2)
    assert coarse_five < F('9.35e-9')
    assert F('.52')-b>2*delta+F('.01')
    five=marked/(b**3*F('.52')**2)
    assert five<F('8.818e-9')
    tri=(om/F('.16'))**2*e**2/2*(1/F('.16')-1/top)
    repaired=near+2*far+coarse_five+tri
    assert F('8.580932e-7')<repaired<F('8.580933e-7')
    print('Repaired old coefficients',float(coarse_five),float(repaired))
    near=2*e**2*om**2*(1/t**3-1/top**3)/3
    qm,qp=top+F('.84')-1-e,top+F('.84')-1+e
    assert t<qm<qp and t+1-e-F('.84')>=2*t
    far=om**2*((qp-t)**3-(qm-t)**3)/(6*t**3*qm)
    assert near<F('1.159e-7') and far<F('6.222e-7')
    total=near+far+five+tri
    assert total<F('7.969e-7')<F('8e-7')
    assert tau+g>D and g+row>W
    assert F(W-g-tau,N)==F('.0051')
    assert F(g-a,N)==F('.51') and F(g,N)+F(row,N)>1
    large=e*F('.0051')*delta/(t1*b)*(om/t1)**2
    central=e*delta**2*om/(t1**2*b*F('.51'))
    assert large<F('3.15e-7') and central<F('1.71e-7')
    assert total+large+central<F('1.282e-6')<F('1.29e-6')
    assert repaired+large+central<F('1.35e-6')
    print('Repaired old merged bound',float(repaired+large+central))
    assert F(11,13)-F('.845')==F(3,2600)
    assert (1-F('.845'))/(2-F('.845'))>F(2,15)
    print('Near, both far charges, sorted five, revised total',*[float(v) for v in (near,far,five,total)])
    print('Merged masks extra, total',*[float(v) for v in (large,central,total+large+central)])
    # Both new decompositions have normalized coefficient entries (z,x).
    for z,x in product((F(0),F(1)),repeat=2):
        assert abs(z+x)<=2 and abs(z-x)<=1
        assert 3*z*z+(2*x-z)**2<=4
    assert 3*F(1,2)**2+F(1,2)**2<=4
    # Bin endpoints used for the restricted-label configurations.
    assert 2*F('.259')>F(1,3)
    assert F('1.000025')-F('.259')<F('.84')
    assert F('.3161')+F('.8421')>1 and 2-F('.3161')-F('.8421')>F('.84')
    assert 2-F('.3159')-F('.8419')<F('.845')

def counted_rows():
    # Include all subsets, preserving distinct slots at equal exponents.
    # The least row is paired off; record the remaining column indices.
    for ex, target in [((6444,6448,6452,10328,10328),8),
                       ((6470,6490,6530,10251,10259),4)]:
        assert sum(ex)==2*N and ex[2]+ex[4]<=D
        result=Counter()
        for i,r in enumerate(ex):
            if not row<=r<=a: continue
            rest=[k for k in range(5) if k!=i]
            for size in range(5):
                for S in combinations(rest,size):
                    h=sum(ex[k] for k in S)
                    assert not(D<h<=V and r+h>V)
                    if g<=h<=D:
                        assert size==2 and r+h>W
                        result[i]+=1
        assert result[0]==4 and result[1]==4
        assert result[2]==(4 if ex[2]<=a else 0)
        assert sum(result.values())-result[0]==target
        stats=Counter()
        check(ex,stats)
        assert stats['merged checks']==1 and stats['five']==1
        print("Slots",ex,"columns by row",dict(result),"after pairing",target)

def sharp_constraints():
    # Columns indexed by 1,p,q,r,pq,pr,qr,common with p,q rows identical.
    def rows(d):
        return [(1,1),(0,0),(0,0),(1,1-d),(1,1),(d,F(1,2)),(d,F(1,2)),(1,1)]
    table=rows(F(1,4))
    costs=[max(abs(b+sign*u) for b,u in table)*F(1,2) for sign in (1,-1)]
    assert costs==[F(1),F(1,8)]
    for d in [F(0), F(1,4), F(1)]:
        # All equations affine in d. Check the whole finite subsystem.
        cols=rows(d)
        for subset in range(8):
            # convert bit mask (p=1,q=2,r=4) to table index
            def col(m): return cols[(0,1,2,4,3,5,6,7)[m]]
            c=col(subset)[0] if subset!=7 else 0
            c+=sum(col(subset^t)[1] for t in (1,2) if subset&t)
            assert c==1
    # Work in Q[w]/(24w^2-8w+1/4). Pairs are constant, linear.
    def sub(x,y): return (x[0]-y[0],x[1]-y[1])
    def mul(x,y):
        p=x[1]*y[1]
        return (x[0]*y[0]-p*F(1,96),x[0]*y[1]+x[1]*y[0]+p*F(1,3))
    def sq(x): return mul(x,x)
    one=(1,0)
    rho=(1,-2)
    for B,A in [(one,one),(one,(1,-4)),((0,4),(F(1,2),0))]:
        # (1-w)(a-rho b)^2 = (1-rho^2)(1-(1-w)b^2)
        assert mul((1,-1),sq(sub(A,mul(rho,B))))==mul(sub(one,sq(rho)),sub(one,mul((1,-1),sq(B))))
    def Q(t): return F(1,4)-8*t+24*t*t
    lo,hi=F('.034'),F('.035')
    assert Q(lo)>0>Q(hi) and 4*hi<1-2*hi
    for _ in range(70):
        mid=(hi+lo)/2
        if Q(mid)>0: lo=mid
        else: hi=mid
    assert F('1.01792314474')**2<1/(1-lo)<1/(1-hi)<F('1.01792314475')**2
    print('Section 19 minima: real 9/8, complex in (1.01792314474, 1.01792314475)')

def parts(n, minimum, left):
    if n>=minimum:
        yield (n,)
        if left>1:
            for x in range(minimum,n//2+1):
                for tail in parts(n-x,x,left-1):
                    yield (x,)+tail

def subsets(mask):
    d=mask
    while True:
        yield d
        if not d: break
        d=(d-1)&mask

def check(p,stats):
    assert tuple(sorted(p))==p and sum(p)==2*N and p[0]>0
    top=(1<<len(p))-1
    exp=[0]*(top+1)
    for d in range(1,top+1):
        exp[d]=exp[d&(d-1)]+p[(d&-d).bit_length()-1]
    small=sum(1<<i for i,x in enumerate(p) if x<=a)
    def band(x,y):
        return sum(1<<i for i,z in enumerate(p) if x<=z<y)
    middle=band(a+1,9001)
    tiny=band(0,tau)
    mask=band(0,row)
    def mu(d): return 1-2*(d.bit_count()%2)
    def base(b):
        return exp[b]<=V and (b.bit_count()<=1 or (b.bit_count()==2 and (b&middle)!=0))
    def ok(n): return base(n&~small)
    stats['all']+=1
    clean=noprime=True
    # Identify the two families by testing the actual subset positions.
    for n in range(1,top):
        if not D<exp[n]<=V: continue
        for m in subsets(small&~n):
            if exp[m]>a: continue
            if exp[n]+exp[m]>N: clean=False
            if m.bit_count()==1 and exp[n]+exp[m]>V: noprime=False
    if not (clean or noprime): return
    stats['private-free']+=int(clean)
    stats['prime-gap']+=int(noprime)
    if noprime and not clean: stats['gap-only']+=1
    target=sum(mu(n) for n in range(top+1) if ok(n)) if small==0 else 0
    Wtest=Htest=direct=split=shape=central=0
    compressed=0
    for n in range(top+1):
        if exp[n]<=W and ok(n):
            Wtest+=mu(n)
            if exp[n]>V:
                central+=1
                # Check unique descending split for upper products.
                rows=0
                for m in subsets(n&small):
                    if not m: continue
                    rem=n^m
                    if (rem&small) and p[(m&-m).bit_length()-1]<p[(rem&small).bit_length()-1]: continue
                    # Equal exponents use slot order to break ties.
                    if (rem&small) and (m&-m)<(rem&small): continue
                    if exp[m]<20 and (rem&small): continue
                    if exp[m^(m&-m)]>=20 or exp[rem]>V: continue
                    assert exp[m]<=a
                    rows+=1
                assert rows==1,(p,n,rows)
        if exp[n]<=V and ok(n):
            direct+=mu(n)
            full=n&~tiny
            for i,z in enumerate(p):
                if not full&(1<<i) or not tau<=z<=a: continue
                t=exp[full]-z
                if ((z<4800 and 15000<=t<=D) or (z>=4800 and 13200<=t<=16000)):
                    assert exp[full]>D
                    direct-=F(mu(n),(full&small).bit_count())
        if exp[n]>D: continue
        core=n&~tiny
        hi=n&~mask
        for i,z in enumerate(p):
            m=1<<i
            if n&m or not tau<=z<=a: continue
            if z>=row and exp[hi]>=g: Htest-=mu(n)
            if not (noprime and ok(n)): continue
            if z<4800: charge=exp[core]>=15000
            else: charge=13200<=exp[core]<=16000
            if charge:
                compressed-=F(mu(n),1+(core&small).bit_count())
            if z>=4800 and exp[core]>=g and not(core&mask): compressed-=mu(n)
    if noprime:
        assert direct+compressed==(Wtest+Htest if p[0]>=tau else target),(p,direct,compressed,Wtest,Htest)
    if noprime:
        # Check merged entries directly, with zero or one tiny-factor core.
        # Accumulate in the basis 1 and i/sqrt(3), without floating point.
        def f(core):
            t=exp[core]
            if not V-a<=t<=D: return F(0)
            if t>=g and not (core&mask): return F(1)
            return F(1,1+(core&small).bit_count())
        merged=old=rational=imag=F(0)
        extra1=extra2=0
        for n in range(top+1):
            if exp[n]>V or not ok(n): continue
            core=n&~tiny
            z=1-sum((f(core^(1<<i)) for i in range(len(p)) if core&(1<<i)&small),F(0))
            x=f(core) if exp[n]<=D else F(0)
            assert (0<=z<=1 and 0<=x<=1) or (-F(1,2)<=z<0 and x==0)
            assert abs(z+x)<=2 and abs(z-x)<=1 and 3*z*z+(2*x-z)**2<=4
            count=(small&~tiny&~n).bit_count()
            merged+=mu(n)*(z-count*x)
            old+=mu(n)*((1-count)*(z+x)+(1+count)*(z-x))/2
            for sign in (-1,1):
                col1=F(z,2)
                col2=-sign*(x-F(z,2))
                row1=1-F(count,2)
                row2=-sign*F(3*count,2)
                rational+=mu(n)*(row1*col1-row2*col2/3)
                imag+=mu(n)*(row1*col2+row2*col1)
            if tiny or not x: continue
            for i in range(len(p)):
                bit=1<<i
                if not small&bit or n&bit: continue
                j=n|bit
                if V<exp[j]<=W and x==1 and core&small:
                    assert g<=exp[n]<=D and (core&small).bit_count()==1
                    assert p[i]<=W-g and min(p[h] for h in range(len(p)) if n>>h&1)>=row
                    extra1+=F(mu(j),2)
                    stats['central override']+=1
                if exp[j]>W and n&mask:
                    v=(n&mask)&-(n&mask)
                    k=top^j
                    assert V<exp[k|v]<=W and V<exp[j^v]<=W
                    assert tau<=exp[v]<=W-g and p[i]>=row and x<=F(1,2)
                    extra2+=mu(j)*x
                    stats['long override']+=1
        assert merged==old==rational and imag==0
        assert merged==direct+compressed+extra1+extra2,(p,merged,direct+compressed,extra1,extra2)
        stats['merged checks']+=1
    if not clean: return
    # Count the two exceptional configurations independently.
    if small and p[0]>=low:
        for A in range(1,top+1,2):
            if not V<=exp[A]<=W: continue
            for i,y in enumerate(p):
                if A&(1<<i) or y>a: continue
                diff=y-p[0]
                if diff<=2 or diff>=tau: split+=1
    if len(p)==5 and p[0]>=row:
        for i in range(1,5):
            if p[i]>a: continue
            for j in range(1,5):
                if i==j: continue
                y,r=sorted(p[k] for k in range(1,5) if k not in (i,j))
                if g<=p[j]+p[0]<=D and g<=y+r<=D and 10200<=p[j]<=10400 and 6400<=y<=6600 and r>=10100:
                    shape+=2
    err=abs(Wtest+Htest-target)
    assert err<=2*split+shape,(p,Wtest,Htest,target,split,shape)
    stats['central present']+=int(central>0)
    stats['nonzero high']+=int(Htest!=0)
    stats['split']+=int(split>0)
    stats['five']+=int(shape>0)
    stats['nonzero error']+=int(err>0)
    stats['error without charge']+=int(err>0 and not split and not shape)

def cutoff(P,i,j):
    # Floating guess is only a starting value.
    q=int(P**(i/j))
    power=P**i
    while q**j>power: q-=1
    while (q+1)**j<=power: q+=1
    return q

def actual(P):
    from array import array
    x=P*P
    h=4*P+3
    stop=cutoff(P,13,40)
    first=cutoff(P,21,25)+1
    last=cutoff(P,19999,20000)
    hits=array('H',[0])*(h+1)
    qset=bytearray(stop*last+1)
    lastrow=bytearray(h+1)
    cells=0
    tot=0
    for m in range(2,stop+1):
        lo=max(first,h//m+1)
        if lo>last: continue
        k0=x//(m*last)+1
        k1=(x+h)//(m*lo)
        for k in range(k0,k1+1):
            b=m*k
            lower=max(lo,x//b+1)
            upper=min(last,(x+h)//b)
            for n in range(lower,upper+1):
                shift=b*n-x
                assert 1<=shift<=h and m*n>h
                hits[shift]+=1
                qset[m*n]=1
                if lastrow[shift]!=m:
                    cells+=1
                    lastrow[shift]=m
                tot+=1
    if P<=2000:
        brute=Counter()
        for m in range(2,stop+1):
            for n in range(first,last+1):
                q=m*n
                if q<=h: continue
                j=q-x%q
                if j<=h: brute[j]+=1
        assert all(hits[j]==brute[j] for j in range(1,h+1))
    count=h+1-hits.count(0)
    largest=max(hits)
    anchor=x+hits.index(largest) if largest else 0
    peak=[]
    if largest:
        for m in range(2,stop+1):
            if anchor%m: continue
            c=anchor//m
            lo=max(first,h//m+1)
            for k in range((c+last-1)//last,c//lo+1):
                if c%k==0: peak.append((m,c//k,k,c))
    assert len(peak)==largest
    ans=(tot,qset.count(1),cells,count,count-hits.count(1),largest,anchor,len(set(t[0] for t in peak)))
    print('P, row cap, n range, pairs, products, cells, labels, repeated labels, max, example, distinct example rows')
    print(P,stop,(first,last),*ans,flush=True)
    print('First positions (m,n,k,actual column)',peak[:4],flush=True)
    return ans

def run():
    bounds()
    complex_certificate()
    sharper_bounds()
    counted_rows()
    sharp_constraints()
    stats=Counter()
    for part in parts(40,2,6):
        check(tuple(x*1000 for x in part),stats)
    # Thin central strips, opposing switches and repeated exponent values.
    for v in (1,2,19,20,999,3197,3198,3199,3200,3300,4000,5000,6399,6400,6450,6500):
        for r in (v,v+1,v+2,v+3,3200,5000,6400,6500):
            for s in (V-1,V,N,W,W+1):
                check(tuple(sorted((v,s-v,r,2*N-s-r))),stats)
    for p in [(6480,6490,10240,10250,6540),(6490,6490,6490,10265,10265),
              (100,100,19800,20000),(10,10,10,19970,20000),
              (3400,15200,21400),(5000,14000,21000)]:
        check(tuple(sorted(p)),stats)
    # Exercise both added configurations without changing the earlier totals.
    special=Counter()
    for seq in ((3240,6460,10300,20000),(3240,6460,13540,16760)):
        check(seq,special)
    assert special['merged checks']==2 and special['central override'] and special['long override']
    print('Two targeted patterns',dict(special))
    rng=Random(2221)
    for _ in range(2000 if '--short' in sys.argv else 24000):
        mode=rng.randrange(3)
        if mode==0:
            a1,a2=sorted(rng.choices(range(6400,6501),k=2))
            y=rng.randint(6400,6600)
            q=rng.randint(16700,16800)
            p=[a1,a2,y,q-a1,2*N-q-a2-y]
        elif mode==1:
            s=rng.choice((V,N,W))
            l,r=rng.randrange(1,4),rng.randrange(1,4)
            p=[]
            for u,k in ((s,l),(2*N-s,r)):
                cuts=[0]+sorted(rng.sample(range(1,u),k))+[u]
                p.extend(j-i for i,j in zip(cuts,cuts[1:]))
        else:
            cuts=[0]+sorted(rng.sample(range(1,2*N),rng.randrange(1,7)))+[2*N]
            p=[j-i for i,j in zip(cuts,cuts[1:])]
        check(tuple(sorted(p)),stats)
    assert stats['five'] and stats['split'] and stats['nonzero high']
    assert stats['merged checks']==stats['prime-gap']
    print(dict(stats))
    expected={1019:(1490,1157,873,570,272,29,1039500,4),
              100151:(1062331,454568,312686,80298,66887,2087,10030343400,26),
              1000037:(17682116,6385587,4223438,844948,735775,12931,1000076837760,56)}
    for P in ((1019,) if "--short" in sys.argv else expected):
        assert actual(P)==expected[P]
    print('All finite checks passed.')

if __name__=='__main__':
    run()

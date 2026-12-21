"""Checks for Rough Labels and Divisor Tests. Python 3.10+, standard library.
Run without -O. Use --short to skip the segmented window.
The numerical integrations illustrate the limits. They do not verify any
asymptotic sieve or prime-product estimate.
"""
import sys
from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction as F
from math import log, exp, isqrt

if not __debug__:
    raise RuntimeError("Run without -O")
sigma = F(1, 20000)
z = F(1, 3)-sigma
a = F(13, 40)
ell = 1-sigma
c = F(4, 25)


def bounds():
    assert z/2-sigma > c
    assert 1-a > 2*c and ell-a > 2*c
    W = F(568, 1000)
    # 1+log(u-1) <= 0.568 u for 2<=u<=3 via the tangent at 1/0.568.
    t = (1-W)/(1+W)
    assert 2*(t+t**3/3+t**5/5+t**7/(7*(1-t*t))) < W
    avg = (W/c)**2 * sigma**2 * (1/c-1/a)
    assert avg < F(1, 10**7)
    point = F(0)
    for i in range(160,325,5):
        lo, hi = F(i,1000), F(i+5,1000)
        D = F(333,1000)-hi
        assert 0 < D < 2*c and hi+D < F(1,3)
        point += 2/D * (1/lo-1/hi) * sigma**2/c
    assert point < F(15,10**7)
    print("density majorant %.13g, pointwise majorant %.13g" % (avg,point))
    t = 1/log(2)
    print("exception exponent %.12f" % (1-t+t*log(t)))


def integrate(f, x, y, n=4000):
    assert n%2 == 0
    h=(y-x)/n
    return h/3*(f(x)+f(y)+sum((2+2*(i%2))*f(x+h*i) for i in range(1,n)))


def mul(P,Q):
    C=[0.]*(len(P)+len(Q)-1)
    for i,x in enumerate(P):
        for j,y in enumerate(Q):
            C[i+j]+=x*y
    return C


def densities(order):
    # H_j(t)=(j+t)*omega(j+t), 0<=t<=1.
    # H_{j+1}(0)=H_j(1), H_{j+1}'(t)=H_j(t)/(j+t).
    H=[1.]
    polys={}
    for j in range(1,7):
        # Approximate 1/(j+t) by the geometric series around t=1/2.
        inv=[0.]
        for _ in range(order):
            inv=mul(inv,[1/(2*j+1),-2/(2*j+1)])
            inv[0]+=2/(2*j+1)
        polys[j]=mul(H,inv)
        H=[sum(H)]+[x/(i+1) for i,x in enumerate(polys[j])]
    def w(x):
        j=int(x)
        u=x-j
        val=0.
        for coef in reversed(polys[j]):
            val=val*u+coef
        return val
    t=float(z/a)
    A=float(a)
    def f(s):
        return w(2/A-s)*(1-log(max(1,s)))
    cuts=[0,2/A-6,1,t]
    prop=sum(integrate(f,x,y,1000) for x,y in zip(cuts,cuts[1:]))
    model=exp(-.5772156649015329)*(1+2*(t-1)-t*log(t))
    C3=integrate(lambda s: log(A/(s-A))/(s*(2-s)),float(z),2*A,16000)
    assert abs(prop-.575588064402)<1e-10 and abs(C3-.4429982035)<1e-9
    print("order %d: R<=U %.12f, limit substitution %.12f, C3 %.12f"
          % (order,prop,model,C3))


def extension_test():
    # A finite model of the index merge, using integer coefficients.
    # The taper is deliberately simple. Testing the exact identity does
    # not require the analytic smoothness used in the inequality.
    cap = 10000
    tiny = [2, 3, 5, 7]
    def rough(n):
        return all(n%p for p in tiny)
    def test(A, B):
        out = [0]*(cap+1)
        for m, r in A.items():
            for n, s in B.items():
                for k in range(m*n,cap+1,m*n):
                    out[k] += r*s
        return out
    def lift(A):
        merged = {}
        for m, r in A.items():
            for d, t in small.items():
                if m*d<=cap:
                    assert m*d not in merged
                    merged[m*d]=r*t
        return merged
    A={m:(m%5)-2 for m in range(1,70) if rough(m)}
    B={n:(n%7)-3 for n in range(1,92) if rough(n)}
    small={1:1}
    for p in tiny:
        small.update({d*p:-mu for d,mu in small.items() if d*p<=60})
    C=test(A,B)
    mask=test(small,{1:1})
    left,right=test(lift(A), B),test(A,lift(B))
    for h in range(1,cap+1):
        assert left[h]==right[h]==mask[h]*C[h]
        if rough(h):
            assert left[h]==C[h]
        else:
            rad=1
            for p in tiny:
                if h%p==0:
                    rad*=p
            if rad<=60:
                assert left[h]==0
    print("Row and column extension identities:",cap,"integers")


def window():
    P=1000037
    H=4*P+3
    length=300000
    start=P*P+1
    def floor_power(b):
        with localcontext() as ctx:
            ctx.prec=55
            r=ctx.power(Decimal(P),Decimal(b.numerator)/b.denominator)
            assert min(r-int(r),1+int(r)-r)>Decimal('1e-30')
            return int(r)
    U,V,Y,Z=map(floor_power,(z,ell,a,F(9,20)))
    rem=list(range(start,start+length))
    fac=[[] for _ in rem]
    limit=isqrt(rem[-1])
    composite=bytearray(limit+1)
    for p in range(2,limit+1):
        if composite[p]:
            continue
        for j in range(p*p,limit+1,p):
            composite[j]=1
        for j in range((-start)%p,length,p):
            while rem[j]%p==0:
                rem[j]//=p
                fac[j].append(p)
    stats=Counter()
    for i,fs in enumerate(fac):
        if rem[i]>1:
            fs.append(rem[i])
        h=start+i
        distinct=list(dict.fromkeys(fs))
        small=[p for p in distinct if p<=Y]
        big=[p for p in distinct if Y<p<=V]
        bases=[(1,1)]+[(p,-1) for p in big]
        bases.extend((p*q,1) for j,p in enumerate(big) if p<=Z
                     for q in big[j+1:] if p*q<=V)
        div=[(1,1)]
        R=1
        for p in small:
            div += [(d*p,-mu) for d,mu in div]
            R*=p
        rows=[1]
        for p in fs:
            if p<=U:
                rows += [d*p for d in rows if d*p<=U]
        B=sum(e for b,e in bases)
        AU=sum(mu for d,mu in div if d<=U)
        AV=sum(mu for d,mu in div if d<=V)
        T0=AU*B
        F0=AU*(B-1)+AV
        target=0
        for b,e in bases:
            for d,mu in div:
                J=b*d
                if J>H:
                    continue
                if small and d%fs[0] and fs[0]*J>H:
                    Q=fs[0]*J
                    if any(Q%m==0 and Q//m<=V for m in rows):
                        continue
                target+=e*mu
        stats['abs_target_off_rough']+=bool(small)*abs(target)
        if R<=U:
            assert target==T0==F0
            stats['inside']+=1
        else:
            stats['outside']+=1
            stats['outside_T0_errors']+=T0!=target
            stats['outside_F0_errors']+=F0!=target
            if len(fs)>4:
                stats['leftover']+=1
                stats['leftover_abs_target']+=abs(target)
            if len(fs)==4 and len(small)==2 and fs[2]>Y:
                v,w,p,q=fs
                if v*p<=V and p<q:
                    assert F0==(1+int(q<=V))
                    if w*q>H:
                        assert target==0
                        stats['eligible_nonedge']+=1
                    else:
                        stats['eligible_edge']+=1
                        stats['edge_errors']+=target!=0
    assert stats['inside']==215253
    assert stats['leftover']==61634
    assert stats['abs_target_off_rough']==887
    assert stats['outside_T0_errors']==50051 and stats['outside_F0_errors']==38342
    assert stats['eligible_nonedge']==7357 and stats['eligible_edge']==622
    assert stats['edge_errors']==335 and stats['leftover_abs_target']==552
    print("first",length,"integers at P =",P)
    for key in sorted(stats):
        print("  %-24s %d" % (key, stats[key]))


if __name__=='__main__':
    bounds()
    extension_test()
    densities(24)
    densities(34)
    if '--short' not in sys.argv:
        window()

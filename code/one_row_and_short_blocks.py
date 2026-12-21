"""Finite consistency checks for One Row and Slowly Growing Row Blocks.

Use Python 3.10+ without -O. No third-party packages.
These are rational bounds and small algebra experiments. They do not
test growth of the exceptional set or the existence of the infinite model.
"""
from fractions import Fraction as Q
from cmath import exp
from math import floor, isqrt, log, pi
from collections import defaultdict
from random import Random


def arithmetic():
    sigma = Q(1, 20000)
    theta = sigma / (1 + sigma)
    alpha0 = (1 + theta) / 2
    assert theta == Q(1, 20001)
    assert (2-2*alpha0)*(1+sigma) == 1
    assert (2-2*(alpha0+Q(1,100)))*Q(117,100)>1
    assert (1-theta)*Q(1,4)-(1-theta)/2 < 0
    assert Q(1,100)-Q(1,8) < 0
    assert Q(1001,1000)-Q(1,2)-Q(83,100)<-Q(32,100)
    assert Q(115,100)/Q(105,100)>1 and Q(185,100)*(1+Q(1,100))<2
    assert Q(1)/Q(185,100)>Q(1,2) and Q(4)/Q(115,100)<Q(36,10)
    assert Q(16,10)*Q(105,100)<Q(18,10)
    assert Q(13,10)/(1+Q(1,100))>Q(12,10)
    assert 4*Q(1,64)<1
    print("theta", theta, "critical amplitude exponent",alpha0)


def primes(a,b):
    return [p for p in range(a,b+1)
            if p>=2 and all(p%d for d in range(2,isqrt(p)+1))]


def balanced(vec):
    """Explicit convex decomposition for any small zero-sum vector."""
    assert sum(vec)==0
    free=[i for i,z in enumerate(vec) if abs(z)<1]
    if len(free)<=1:
        if not free:
            yield Q(1),vec
        else:
            assert vec[free[0]]==0
            for sign in (-1,1):
                w=vec[:]
                w[free[0]]=sign
                yield Q(1,2),w
        return
    i,j=free[:2]
    up=min(1-vec[i],1+vec[j])
    down=min(1+vec[i],1-vec[j])
    for h,prob in [(up,down/(up+down)),(-down,up/(up+down))]:
        v=vec[:]
        v[i]+=h
        v[j]-=h
        for p,w in balanced(v):
            yield p*prob,w


def rounding():
    count = 0
    for n in range(1,9):
        v=[Q(((5*i+1)%11)-5,10) for i in range(n)]
        v=[x-sum(v)/n for x in v]
        m=[Q(0)]*n
        mass=0
        for p,w in balanced(v):
            assert all(abs(a)==1 for a in w) and abs(sum(w))<=1
            mass+=p
            m=[a+p*b for a,b in zip(m,w)]
            count+=1
        assert mass==1 and m==v
    print("Balanced rounding leaves checked",count)


def phase_and_scale():
    # Artificial dimensions, chosen to exhibit multiple frequencies.
    N,M,K = 100000000,40,4000
    rows = list(range(M, (105*M+99)//100))
    assert len(rows)==2
    arc_count=630
    assert 2*pi/arc_count<0.01
    lists=defaultdict(list)
    for t in range(N//200,N//100+1):
        key=tuple(floor((t*log(m)%(2*pi))*arc_count/(2*pi)) for m in rows)
        lists[key].append(t)
        if len(lists[key])>=3:
            break
    times=max(lists.values(),key=len)
    assert len(times)>=2
    z={m:exp(1j*times[0]*log(m)) for m in rows}
    lower=Q(6,5)*M*K
    upper=Q(9,5)*M*K
    length=Q(0)
    pairs=0
    for p in primes(K,2*K):
        for m in rows:
            left=max(lower,Q(m*p*N,N+1))
            right=min(upper,Q(m*p))
            if 13*K<=10*p<=16*K:
                assert right-left==Q(m*p,N+1)
            if right<=left:
                continue
            x=float((left+right)/2)
            for t in times:
                assert abs(z[m]*exp(1j*t*log(p))-exp(1j*t*log(x)))<.03
            length+=right-left
            pairs+=1
    H=Q(K,N)
    # Normalize both the integration variable and the sum.
    assert length/((M*K)*(M*H)) == (length/(M*K))/(M*H)
    assert Q(N*N,M*K)*M*H == N
    print("Aligned frequencies",len(times),"occupied pairs",pairs,
          "normalized integral",float(length/((M*K)*(M*H))))


def divisor_check():
    P=401
    N=P
    rows=range(8,16)
    columns=range(25,50)
    start=P*P
    end=start+P
    rand=Random(20261220)
    # Make one genuine completely multiplicative sign sequence.
    f=[1]*(end+1)
    sieve=bytearray(end+1)
    for p in range(2,end+1):
        if sieve[p]:
            continue
        if p*p<=end:
            sieve[p*p::p]=bytes([1])*((end-p*p)//p+1)
        if rand.getrandbits(1):
            d=p
            while d<=end:
                for j in range(d,end+1,d):
                    f[j]*=-1
                d*=p
    a={m:exp(1j*37*log(m)) for m in rows}
    score=0
    raw=0j
    seen=defaultdict(int)
    for n in columns:
        term=0j
        for m in rows:
            term+=a[m]*sum(f[start//(m*n)+1:end//(m*n)+1])
        beta=term.conjugate()/abs(term) if term else 0
        score+=abs(term)
        for m in rows:
            for k in range(start//(m*n)+1,end//(m*n)+1):
                h=m*n*k
                seen[h]+=1
                assert f[h]==f[m]*f[n]*f[k]
                raw+=a[m]*f[m]*beta*f[n]*f[h]
    assert abs(score-raw)<1e-9 and max(seen.values())>1
    print("Occupied labels",len(seen),"max positions",max(seen.values()),
          "adaptive sum",score)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    arithmetic()
    rounding()
    phase_and_scale()
    divisor_check()
    print("All finite checks passed.")

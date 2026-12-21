"""Arithmetic for 'A Parity Obstruction for the Final Row Bounds'.
Python 3.9+, standard library only. Run python endpoint_obstruction.py
Add odd roots as arguments for finite tables, e.g.
python endpoint_obstruction.py 1000037 10000139
The root checks use O(P) memory. All cells use the actual lower root P.
"""
from fractions import Fraction as Q
from math import log
import sys


def check(ok):
    if not ok:
        raise ArithmeticError("A bound or a table entry failed")


def logs(a, b, terms=40):
    # log(a/b) = 2 atanh((a-b)/(a+b)), with a geometric tail.
    x = Q(a-b, a+b)
    check(0 <= x < 1)
    s = 2*sum(x**(2*j+1)/(2*j+1) for j in range(terms))
    return s, s+2*x**(2*terms+1)/((2*terms+1)*(1-x*x))


def report(title, lo, hi):
    print(f"{title:30s} {float(lo):.10f} .. {float(hi):.10f}")


def constants():
    n, unit = 20000, 10**13
    d = 45*n//100
    def up(x, y):
        return -((-x)//y)
    # A2(i/n), i/n in [.9,1.1]. Increasing here. Store integer bounds.
    lo = [0]*(2*n+1)
    hi = [0]*(2*n+1)
    for i in range(2*d, 2*n-2*d+1):
        l, h = logs(i-d, d, 10)
        lo[i] = int(l*n*unit/i)
        hi[i] = int(h*n*unit/i)+1
    # A4(2) = (A2*A2)(2)/6.
    ql = Q(sum(lo[i]*lo[2*n-i-1] for i in range(2*d,2*n-2*d)),6*n*unit**2)
    qh = Q(sum(hi[i+1]*hi[2*n-i] for i in range(2*d,2*n-2*d)),6*n*unit**2)
    report("A4(2)", ql, qh)
    check(Q(898,10**6)<ql<qh<Q(901,10**6))
    l = logs(79*155,45*121)
    h = [v/2 for v in logs(99*121,79*101)]
    s = [l[0]+h[0]+Q(2,5)*ql, l[1]+h[1]+Q(2,5)*qh]
    report("Modified mass", *s)
    floor = Q(3,2)*logs(53,27)[1]
    check(s[0]>Q(10139,10000)>floor)
    check(Q(10139504,10000000)<s[0]<s[1]<Q(10139509,10000000))
    check(Q(12,5)*ql/s[1]>Q(2,1000))
    bound = (l[0]**2/logs(79,45)[1]+h[0]**2/logs(99,79)[1])/s[1]**2
    print("Two-band lower bound          ",float(bound))
    check(bound > Q(1313,1000))
    check(Q(53,93)+Q(2,5)<Q(97,100))
    # Integral of A2 from 2d. At bin i for t, 2-t decreases.
    al, ah = [0]*(2*n+1), [0]*(2*n+1)
    for j in range(2*d+1,2*n-2*d+1):
        al[j]=al[j-1]+lo[j-1]
        ah[j]=ah[j-1]+hi[j]
    sl,sh=logs(31,9)
    sl+=2*ql
    sh+=2*qh
    report("Even mass",sl,sh)
    lower = upper = 0
    for i in range(d,n):
        # Prime profile before normalization: 2(1+integral A2)/(2-t).
        j = 2*n-i
        pl = 2*(unit*n+al[j-1-d])//j
        ph = up(2*(unit*n+ah[j-d]),j-1)
        lower += pl**2*unit//(i+1)
        upper += up(ph**2*unit,i)
        # Composite density A2(t), with profile 2A2(2-t).
        if i>=2*d:
            lower += 4*lo[j-1]**2*lo[i]//n
            upper += up(4*hi[j]**2*hi[i+1],n)
    gl = Q(lower,unit**3)/sh**2
    gh = Q(upper,unit**3)/sl**2
    report("Even profile square",gl,gh)
    check(Q(128318,100000)<gl<gh<Q(128341,100000))
    c0 = Q(3,2)*logs(53,27)[0]
    lower_ratio = Q(53,93)*c0*(1+Q(al[2*n-2*d],unit*n))/sh
    print("Lower-edge ratio exceeds      ",float(lower_ratio))
    check(lower_ratio>Q(483,1000))
    print("All directed comparisons passed. Display is rounded.\n")


def floor_power(p,k):
    a,b=1,p
    target=p**k
    while b-a>1:
        m=(a+b)//2
        if m**100<=target:
            a=m
        else:
            b=m
    return a


def cell(p):
    if p<9 or p%2==0:
        raise ValueError("Use odd roots P >= 9.")
    y,b,c=(floor_power(p,k) for k in (45,79,99))
    first,h=p*p+1,4*p+3
    row=bytearray([1])*(p+1)
    f=bytearray([1])*h
    for a in range(2,y+1):
        if row[a]:
            row[a::a]=bytes(p//a)
            i=-first%a
            f[i::a]=bytes((h-1-i)//a+1)
    # For survivors f=1+number of hits=tau(n)/2.
    for a in range(y+1,p+1):
        if row[a]:
            for i in range(-first%a,h,a):
                if f[i]:
                    f[i]+=1
    # A prime cube times a different prime has the same tau as a
    # squarefree triprime. Move it to a separate slot. A composite a
    # cannot have a^3 dividing a survivor because Omega <= 4.
    for a in range(y+1,p+1):
        if a**3*(y+1)>first+h-1:
            break
        if row[a]:
            r=a**3
            for i in range(-first%r,h,r):
                if f[i]:
                    check(f[i]==4)
                    f[i]=5
    count=[f.count(i) for i in range(9)]
    check(sum(count)==h and not count[7])
    s=h-count[0]
    e=2*(count[2]+count[5]+count[6]+count[8])
    # Modified weights are computed in fifths. Every semiprime has
    # only its smaller prime as a row. A quadruple has seven rows.
    total=2*count[8]
    g=[0,0,0]
    energy=[0,0,0]
    bad=[0,0,0]
    occupied=[0,0,0]
    for a in range(y+1,p+1):
        if not row[a]:
            continue
        v=f[-first%a::a]
        z=len(v)-v.count(0)
        semi,four=v.count(2),v.count(8)
        ze=2*(semi+four+v.count(5)+v.count(6))
        u=10 if a<=b else 5 if a<=c else 0
        total+=u*semi
        zm=u*semi+2*four
        for i,(w,diagonal) in enumerate(((z,z),(ze,2*ze),(zm,u*u*semi+4*four))):
            g[i]+=w
            occupied[i]+=int(w>0)
            energy[i]+=a*(w*w-diagonal)
            # Also record the incorrect off-diagonal convention for comparison.
            bad[i]+=a*(w*w-(5 if i==2 else 1)*w)
    check(s-g[0]<=count[1])
    check(e-g[1]==-12*count[8]-8*count[6]-4*count[5])
    check(total-g[2]==-12*count[8])
    print("Root",p,"actual primes",count[1],"squarefree quadruples",count[8])
    for i,(label,S,scale) in enumerate((("Ordinary",s,1),("Even",e,1),("Modified",total,5))):
        if S:
            print(f"  {label:9s} S={S/scale:.1f} ({S}/{scale}) B={(S-g[i])/scale:.1f}"
                  f" occupied={occupied[i]} R/S={scale*occupied[i]/S:.8f}"
                  f" S*log(P)/H={S*log(p)/(scale*h):.8f} B/S={1-g[i]/S:.8f}"
                  f" distinct={energy[i]/S**2:.9f} naive={bad[i]/S**2:.9f}")


if __name__=="__main__":
    constants()
    for p in map(int,sys.argv[1:]):
        cell(p)

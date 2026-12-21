"""Check constants for 'How Concentrated Can Excess Row Hits Be?'
Run python row_concentration.py with Python 3.9 or later. Standard library only.

First part: rational inequalities and integer upper sums, no floating-point
decisions. Second part: a numerical model for comparison, not a proof.
"""
from fractions import Fraction as Q
from math import log, sqrt


def check(v):
    if not v:
        raise ArithmeticError("A numerical inequality failed")


def ceildiv(a, b):
    return -((-a)//b)


def exact():
    # x=13/40 gives (1+x)/(1-x)=53/27.
    x = Q(13, 40)
    slow = 3*sum(x**(2*j+1)/(2*j+1) for j in range(12))
    check(slow > Q(101168, 100000))
    # t=i/n. All scaled function values are rounded toward +infinity.
    n, u = 100000, 10**12
    d = 45*n//100
    s = 101168
    mass = excess = pair = mp = ep = 0
    beta, bp = 35*u//8, 17*u//4
    for i in range(d+1, n+1):
        # Prime mass <= 1/(i-1). Composite mass <= log((t-d)/d)/(i-1)
        # for t>2d (here d in the comment is the exponent 0.45).
        p = ceildiv(u, i-1)
        if i > 2*d:
            # Alternating Taylor upper bound of degree seven for log(1+x).
            a = i-2*d
            num = sum((-1)**(k+1)*(420//k)*a**k*d**(7-k)
                      for k in range(1, 8))
            q = ceildiv(u*num, 420*d**7*(i-1))
        else:
            q = 0
        cap = ceildiv(6*n*u*100000, s*(4*n-3*i))
        mp += p
        ep += p*max(0,cap-u-bp)
        mass += p+q
        excess += (p+q)*max(0, cap-u-beta)
        def cost(v, r, den):
            prime_charge = r*(2*(i-1)-n)*u//(2*n*den)
            comp_charge = r*u//(6*den)
            return cap*(p*max(v-prime_charge,0)+q*max(v-comp_charge,0))
        pair += cost(cap, 286, 25)

    m = Q(mass,u)
    e = Q(excess,u*u)
    b = Q(beta,u)
    k = Q(143,25)+Q(pair,u**3)
    prime_mass = Q(mp,u)
    prime_req = (1-prime_mass-Q(ep,u*u))/Q(bp,u)
    positive = (1-m-e)/b
    outside = 1-m-e-b*m/20
    table = [('M upper',m),('excess integral upper',e),
             ('mass required lower',positive),('excess outside 5% lower',outside),
             ('pair upper',k),('prime mass upper',prime_mass),
             ('prime excess integral upper',Q(ep,u*u)),('prime mass required lower',prime_req)]
    print("Directed arithmetic (displayed as decimals for reading)")
    for label, value in table:
        print(f"  {label:31s} {float(value):.10f}")
    check(m<Q(809255,1000000))
    check(e<Q(11056,1000000))
    check(positive>Q(4105,100000))
    check(outside>Q(25,10000))
    check(k<Q(8297871,1000000))
    check(prime_mass<Q(798514,1000000))
    check(Q(ep,u*u)<Q(14321,1000000))
    check(prime_req>Q(44,1000))
    check(prime_req>Q(55,1000)*prime_mass)
    check(1/m>Q(1235,1000))
    check(1/m-Q(166,10)*Q(1,20)>Q(405,1000))
    print("All rational comparisons passed.")


def model(n):
    # Buchstab table at multiples of 1/n, integrated by trapezoids.
    # n is a multiple of 9, so a t step 0.45/n hits all breakpoints.
    end = 40*n//9
    b = [0.0]*(end+1)
    for i in range(n,2*n+1):
        b[i] = n/i
    v = 1.
    for i in range(2*n+1,end+1):
        v += (b[i-n-1]+b[i-n])/(2*n)
        b[i] = v*n/i
    m = g = f = 0.
    for j in range(n,20*n//9+1):
        t = 0.45*j/n
        dm = (1+log(max(1.,(t-.45)/.45)))/j
        if j==n or j==20*n//9:
            dm *= .5
        r = b[end-j]/b[end]
        m += dm
        g += dm*r
        f += dm*r*r
    print(f"  n={n:6d}  M={m:.9f}  G/S={g:.9f}  model F2/S^2={f:.9f}"
          f"  Cauchy={sqrt(m*f):.9f}")


if __name__ == "__main__":
    exact()
    print("Buchstab comparison (floating-point, no assertion about actual rows)")
    for mesh in (9000, 36000, 144000):
        model(mesh)

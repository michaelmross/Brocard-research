"""Check the constants in 'A Divisor Test for the Modified Parity Weight'.
Run python divisor_separation.py with Python 3.9 or later. No dependencies.
Integer and Fraction comparisons decide the assertions. Floating point is
used only for display. No prime counts or asymptotic claims are assumed
verified by this script.
"""
from fractions import Fraction as Q


def check(test):
    if not test:
        raise ArithmeticError("An enclosure failed")


def logs(x, steps=40):
    """Lower and upper rational bounds for log(x), x >= 1."""
    z = (x - 1) / (x + 1)
    check(isinstance(z, Q) and 0 <= z < 1)
    p = 2 * sum(z**(2*k+1)/(2*k+1) for k in range(steps))
    return p, p+2*z**(2*steps+1)/((2*steps+1)*(1-z*z))


def omega2hi(x):
    return (1 + logs(x-1)[1])/x


def bounds():
    w3 = Q('0.5644')
    w = Q('0.562')
    check(w < omega2hi(Q(3)) < w3 and w < omega2hi(Q(5,2)) < w3)
    check((1+logs(Q(2))[0])/3 > w and (1+logs(Q(3,2))[0])*Q(2,5) > w)
    check(logs(Q(2))[1] < 1)
    jensen = 1 + logs(Q(2))[1] + sum(omega2hi(2+Q(2*i+1,8)) for i in range(4))/4
    check(jensen < Q('2.2466'))
    check(Q('2.2466') + (w3-w)/2 < 4*w)
    print("Jensen bound for 4*omega(4):    ",float(jensen))

    a, d = Q(9,25), Q(9,20)
    delta = Q(1,10000)
    C = Q(4,3) - 2*delta
    s = Q(11,4)
    check(2 < s < 4 and 2 < C/a < 4)
    bins = 180
    grid = [a+(d-a)*j/bins for j in range(bins+1)]
    Jlo, Jhi = Q(0), Q(0)
    for l,b in zip(grid,grid[1:]):
        v = (C-b)/s
        check(Q('0.32') < v < a <= l)
        check(4 < (2-b)/v < (2-l)/v < 5)
        h1,h2 = logs(b/l,5)
        Jlo += h1/(C-b)
        Jhi += h2/(C-b)
    check(Q('0.24024208') < Jlo < Jhi < Q('0.24024209'))
    base = 2*logs(C/a-1)[0]/C
    credit = 2*logs(s-1)[0]*Jlo
    ordinary = s*w*Jhi
    price = base + credit - 2*ordinary
    print("J:                              ",float(Jlo),float(Jhi))
    print("Initial lower coefficient:      ",float(base))
    print("Complement lower coefficient:   ",float(credit))
    print("Ordinary cofactor upper bound:  ",float(ordinary))
    print("Survivor floor before errors:   ",float(price))
    check(price > Q('1.01814'))
    # e^{-gamma} < 1. Reserve 10^-5 in each lower sieve function.
    loss = Q(1,10**5)*(1/a+s*Jhi)
    check(loss < Q('0.000035'))
    check(price-loss > Q('1.01811'))
    print("After sieve-function allowance: ",float(price-loss))
    check(price-loss-Q('1.0141') > Q('0.0039'))

    check(base+credit-loss > Q('1.76070'))
    check(ordinary < Q('0.37130'))
    check((Q('1.76069')-Q('1.0141'))/2 > Q('0.3732'))
    check(Q('1.76069')-2*Q('0.37130') > Q('1.0180'))
    check(Q('1.0180')-Q('1.0141') == Q('0.0039'))

    # Independently upper-bound the mass of the endpoint construction.
    # Q4 = integral A2(t) A2(2-t) dt/6. The two factors are monotone
    # in opposite directions on [0.9, 1.1]. Round up at scale 10^12.
    n,scale = 10000,10**12
    left,right=9*n//10,11*n//10
    vals={}
    check(logs(Q(13,9))[1] < 1)
    for i in range(left,right+1):
        vals[i] = int(logs(Q(i,1)/(n*d)-1,10)[1]*scale*n/i)+1
    Q4hi=Q(sum(vals[i+1]*vals[2*n-i] for i in range(left,right)),6*n*scale**2)
    mass=logs(Q(79*155,45*121))[1]+logs(Q(99*121,79*101))[1]/2+Q(2,5)*Q4hi
    print("Modified mass upper bound:      ",float(mass))
    check(mass < Q('1.013952'))
    print("Gap above modified mass:        ",float(price-loss-mass))
    print("All rational comparisons passed.")


if __name__ == '__main__':
    bounds()

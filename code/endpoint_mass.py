"""Directed checks for 'How Much Can the Final Rows Detect?'
Run python endpoint_mass.py. Requires Python 3.9+, standard library only.
All decisions use integer or rational bounds. Floating point is for display.
This checks numerical constants, not the analytic lemmas.
"""
from array import array
from fractions import Fraction as Q


def check(ok):
    if not ok:
        raise ArithmeticError("Bound failed")


def hi(a, b):
    return -((-a)//b)


def logs(x):
    """Enclose log(x) for rational x >= 1 using the atanh series."""
    x = Q(x)
    check(x >= 1)
    z = (x-1)/(x+1)
    l = 2*sum(z**(2*i+1)/(2*i+1) for i in range(50))
    return l, l+2*z**101/(101*(1-z*z))


def show(tag, *nums):
    print(f"{tag:40s}", *(f"{float(x):.10f}" for x in nums))


c, d, k = Q(4,3), Q(9,20), Q(137,100)
x0,x1 = Q(83,125),Q(9,10)
w4, w4hi = Q('.56145'),Q('.56153')
w3 = Q('.56')


def moments():
    # Each exponent is convex, so test the endpoints of each interval.
    b=lambda x:k*(c-x)
    check(b(1)>d and b(d)<3*d)
    gap1=min(2-t-Q(1,3)-max(1,b(t)) for t in (d,x0))
    gap2=min(2-t-Q(5,12)-max(Q(2,3),b(t)) for t in (x0,x1))
    gap3=min(2-t-Q(1,2)-b(t) for t in (x1,1))
    show("Moment margins (last also needs 1-t)",gap1,gap2,gap3)
    check(min(gap1,gap2,gap3)>Q('.0023'))


def buchstab(n=360000, unit=10**16):
    # g(x) = x omega(x). The node error in the Euler rule
    # g(x+h) = g(x)+h omega(x-1)+error is at most h^2/2.
    lo=array('q',[unit])*(6*n+1)
    up=array('q',[unit])*(6*n+1)
    step=hi(unit,2*n*n)
    for j in range(2*n,6*n):
        lo[j+1]=lo[j]+lo[j-n]//(j-n)-step
        up[j+1]=up[j]+hi(up[j-n],j-n)+step
    def point(x):
        x=Q(x)
        j=int(x*n)
        check(n<=j<=6*n)
        pad=Q(1,n) if j!=x*n else 0
        return Q(n*lo[j],j*unit)-pad,Q(n*up[j],j*unit)+pad
    pad=hi(unit,n)
    pos=0
    for j in (3,4,5):
        l,u=unit,0
        for i in range(j*n,(j+1)*n):
            a=n*lo[i]//i-pad
            b=hi(n*up[i],i)+pad
            l=min(l,a)
            u=max(u,b)
            if j==3:
                pos+=max(0,b-56145*(unit//100000))
        l,u=Q(l,unit),Q(u,unit)
        show(f"omega on [{j},{j+1}]",l,u)
        if j==3:
            check(w3<l<u<Q('.568'))
        if j==4:
            check(w4<l<u<w4hi)
    pos=Q(pos,unit*n)
    show("Positive integral upper",pos)
    check(pos<Q('.00030'))
    return point


def masses(point):
    m0,m1=(x/d-Q(1,2) for x in point(2/d))
    show("Ordinary composite mass",m0,m1)
    show("Maximum weight",2*m0,2*m1)
    check(Q('1.49552') < 2*m0 < 2*m1 < Q('1.49558'))
    l,u=logs(Q(53,27))
    check(k*(w4/d-Q(1,2))>Q(3,2)*u)
    edge=Q('.4502')
    rl,rh=logs(edge/d)
    forced=(2*w3/d-2/(c-edge))*rl
    left=k*(w4/d-Q(1,2)-Q('.568')/d*rh)
    show("Forced band mass lower",forced)
    show("Mass after deletion lower",left)
    check(forced>Q('.000099') and left>Q('1.0235'))
    check(Q('1.0235')>Q(3,2)*u)
    check(2*(w4/d)-k*(w4hi/d-Q(1,2))>Q('1.45'))


def scalar(point):
    # Bound the entire variable-parameter one-step family.
    osc=w4hi-w4
    tail=Q(2)/c*(Q('.00030')+Q(6,5)*osc)
    initial=Q(2)/c*5*osc
    small=2-2*Q(53,27)*w3
    medium=2*(1+logs(Q(3,2))[1]-Q(5,2)*w3)
    top=2*(logs(1/w4)[1]-w4)
    check(small<0 and medium<top)
    integral=logs(Q(81,53))[1]/c
    s0,s1=logs(Q(53,27))
    upper=Q(3,2)*s1+initial+tail+top*integral
    show("Ideal one-step upper",upper)
    check(upper<Q('1.023'))
    # A permissible piecewise choice. All integrals below are in the
    # fixed-power limit. Use monotone enclosure on the last band.
    a,b,s=Q('.315'),Q('.353'),Q('2.78')
    check((c-b)/s<=b and s*(2-b)/(c-b)>4)
    h_a=(point(c/a)[0]-w4hi)/a
    h_b=(point(c/b)[1]-w4)/b
    saving=2*(1+logs(s-1)[0]-s*w4hi)
    check(saving>0)
    lower=Q(3,2)*s0+2*(h_a-h_b)+saving*logs(d*(c-b)/(b*(c-d)))[0]/c
    show("Ideal one-step witness lower",lower)
    check(lower>Q('1.0211'))
    # The 180-bin pointwise substitution in the preceding note.
    C=c-Q(2,10000)
    z=Q('.36')
    def J(side):
        return sum(logs((z+Q(i,2000))/(z+Q(i-1,2000)))[side]/(C-z-Q(i,2000))
                   for i in range(1,181))
    low=2/C*logs(C/z-1)[0]-(4-2*logs(Q(7,4))[0])*J(1)
    high=2/C*logs(C/z-1)[1]-(4-2*logs(Q(7,4))[1])*J(0)
    show("180-bin pointwise substitution",low,high)
    check(Q('.79976')<low<=high<Q('.79978'))


if __name__=='__main__':
    moments()
    table=buchstab()
    masses(table)
    scalar(table)
    print("All directed comparisons passed.")

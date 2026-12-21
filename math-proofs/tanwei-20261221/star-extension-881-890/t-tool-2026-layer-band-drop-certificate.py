"""Explicit drop-budget certificates for the fixed-b tree control problem.

Only standard library. A block certificate assumes a true trajectory has
all pre-step y=Y-1/4 in [-t,t], theta in [0,1], and nonnegative net drop.
It is a universal bound, not an optimizer or numerical passage claim.
"""
from fractions import Fraction as Q


def toeplitz_cost(weights,rho):
    """Half the true finite Toeplitz quadratic and the sharp mass bound."""
    h=tuple(map(Q,weights));r=Q(rho);n=len(h)
    if not n or not 0<=r<1:raise ValueError("nonempty list and 0<=r<1")
    c=p=Q(0)
    for x in h:
        c+=x*x/2+x*p
        p=r*(p+x)
    mass=sum(h,Q(0))
    lo=(1+r)*mass**2/(2*(n*(1-r)+2*r))
    assert c>=lo
    return c,lo


def equality_vector(n,rho):
    r=Q(rho)
    if type(n) is not int or n<1 or not 0<=r<1:raise ValueError("bad Toeplitz shape")
    if n==1:return (Q(1),)
    return (1/(1+r),)+((1-r)/(1+r),)*(n-2)+(1/(1+r),)


def band_budget(b,delta,t,eta):
    """Return drop <= slope*n+offset for a nonnegative-drop true block."""
    d,t,e=map(Q,(delta,t,eta))
    if (type(b) is not int or b<2 or not 0<d<=Q(1,100)
            or not 0<=t<=Q(1,100) or not 0<e<=Q(1,100)):
        raise ValueError("b>=2, delta, eta <= 1/100, absolute |y| radius <= 1/100")
    d0=d+5*t*t
    D=d+2*t*t+20*t**3
    A=Q(1,2)-2*t-e
    B=Q(1,4)-5*t-e
    r=(1-e)**2/b
    k=min(2*A,B*(4-2*e)/(b*r))
    C=(1+r)/(2*(1-r))
    d_r=2*r/(1-r)
    # Leading quadratic budget and explicit price of all discarded controls.
    s=D*D/(4*k*C)
    s_bad=64*d0**3/e
    return {"slope":s+s_bad,"offset":s*d_r,"leading":s,
            "good_constant":k*C,"bad_slope":s_bad,"kernel_ratio":r}


def min_steps(b,delta,t,eta,drop):
    a=band_budget(b,delta,t,eta);g=Q(drop)
    if g<0:raise ValueError("block drop must be nonnegative")
    x=max(Q(0),(g-a["offset"])/a["slope"])
    return -(-x.numerator//x.denominator)


def overshoot_cap(delta,y):
    """Certified universal drop on first crossing of the positive Y=y+1/4.

    If the trial starts at any previous Y at least y+1/4, the next Y is
    at least y+1/4 minus the returned cap. No square root evaluation.
    """
    d,y=map(Q,(delta,y))
    if not 0<d<=Q(1,100) or abs(y)>Q(1,100):
        raise ValueError("outside local certified crossing window")
    # b-infinite minimum: drop = (delta+2(x-1/2)^2)^2/(4*((1-x)^2+2/q)).
    # x=sqrt(1/4+y), |x-1/2|<=2|y|, the denominator >=4*(2/q)>=1.
    return (d+8*y*y)**2

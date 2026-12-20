"""A216: exact open multiplicative cover for two-invariant slope windows.

Intervals are OPEN. A mere endpoint touch fails. Inner interval bounds
can certify coverage; outer intervals including the extreme tails can
certify an uncovered phase. Fractions avoid vertex rounding.
"""
from fractions import Fraction as Q
from math import isqrt


def open_components(intervals,rho):
    rho=Q(rho)
    if not 0<rho<1:
        raise ValueError("require 0<rho<1")
    T=1/rho
    lifted=[]
    for lo,hi in intervals:
        lo,hi=Q(lo),Q(hi)
        if not 0<lo<hi:
            raise ValueError("strict positive open interval required")
        while lo<1:
            lo*=T
            hi*=T
        while lo>=T:
            lo*=rho
            hi*=rho
        while hi>1:
            if lo<T:
                lifted.append((lo,hi))
            lo*=rho
            hi*=rho
    merged=[]
    for lo,hi in sorted(lifted):
        if merged and lo<merged[-1][1]:
            x,y=merged.pop()
            merged.append((x,max(hi,y)))
        else:
            merged.append((lo,hi))
    return tuple(merged)


def circle_covers(intervals,rho):
    return any(a<1 and b>1/Q(rho) for a,b in open_components(intervals,rho))


def phase_covered(q,intervals,rho):
    q,rho=Q(q),Q(rho)
    if not (q>0 and 0<rho<1):
        raise ValueError("require positive q and 0<rho<1")
    while q<1:
        q/=rho
    while q>=1/rho:
        q*=rho
    return any(a<q<b for a,b in open_components(intervals,rho))


def sqrt_bounds(x,scale=10**10):
    x=Q(x)
    if x<0 or scale<1:
        raise ValueError("invalid square-root bound")
    w=x*scale**2
    k=isqrt(w.numerator//w.denominator)
    a=Q(k,scale)
    return a, a if a*a==x else Q(k+1,scale)


def norm_rect(t,r,d,kappa):
    """B=d*sqrt(t^2+kappa^2*r^2), C=sqrt(t^2+r^2)."""
    t,r,d,k=map(Q,(t,r,d,kappa))
    if min(t,r)<0 or min(d,k)<=0 or t==r==0:
        raise ValueError("invalid true coordinate shape")
    b0,b1=sqrt_bounds(t*t+k*k*r*r)
    c0,c1=sqrt_bounds(t*t+r*r)
    return d*b0,d*b1,c0,c1


def profile_windows(rho,d,kappa,gamma,depth):
    """Return inner and OUTER covers; outer covers ALL infinite tail shapes."""
    rho,d,kappa,gamma=map(Q,(rho,d,kappa,gamma))
    if not (0<rho<1 and min(d,kappa,gamma)>0 and depth>=0):
        raise ValueError("invalid family parameters")
    inner=[];outer=[]
    for k in range(depth+1):
        e=rho**k
        for t,r in ((1,e),(e,1)):
            b0,b1,c0,c1=norm_rect(t,r,d,kappa)
            inner.append((b1,b0+c0/gamma))
            outer.append((b0,b1+c1/gamma))
    e=rho**(depth+1)
    for axis,near in (((1,0),(1,e)),((0,1),(e,1))):
        b0,*_=norm_rect(*axis,d,kappa)
        _,b1,_,c1=norm_rect(*near,d,kappa)
        outer.append((b0,b1+c1/gamma))
    return inner,outer


def true_window(B,C,delta,gamma):
    """Evaluate for exact rational physical B,C when available."""
    B,C,delta,gamma=map(Q,(B,C,delta,gamma))
    if min(B,C,delta,gamma)<=0:
        raise ValueError("positive profile data required")
    return B+C*C/(delta+gamma*C), B+C/gamma


if __name__=="__main__":
    inner,_=profile_windows(Q(1,4),Q(1,8),Q(3,2),4,2)
    _,outer=profile_windows(Q(1,2),Q(1,4),2,20,2)
    print("nonradial positive inner circle:",circle_covers(inner,Q(1,4)))
    print("internal phase 9/20 still uncovered by outer circle:",not phase_covered(Q(9,20),outer,Q(1,2)))

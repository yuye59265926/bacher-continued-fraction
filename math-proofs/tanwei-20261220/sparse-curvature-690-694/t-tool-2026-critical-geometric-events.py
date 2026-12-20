"""A217: exact event tests for non-synchronous p=1 or p=2 geometric leaves.
The criterion uses actual physical depth delta, strict predecessors, and
a known d+(gamma-u)^(-1) tail. Finite tests are not a germ decision
when the ladders have irrational logarithmic periods.
"""
from fractions import Fraction as Q


def q_at_event(w,d,c,delta=1):
    w,d,c,delta=map(Q,(w,d,c,delta))
    if not (w>0 and delta>0 and 0<d<c):
        raise ValueError("bad physical data")
    a=1/(c-d)
    return d*w+w*w/(delta+a*w)


def signed_event(w,tprev,rprev,d,c,delta=1,p=1):
    """Return positive (visible), zero (touch), negative (open left gap)."""
    w,t,r,d,c=map(Q,(w,tprev,rprev,d,c))
    if p not in (1,2) or not (0<t<w and 0<r<w):
        raise ValueError("need p in {1,2} and strict predecessors")
    q=q_at_event(w,d,c,delta)
    v=q/(c*w)
    if 2*v**p>=1:
        raise ValueError("event not yet in the small-height regime")
    return (t/w)**p+(r/w)**p-v**p


def gap_rate(t,r):
    t,r=map(Q,(t,r))
    if min(t,r)<=0:
        raise ValueError("positive axis scales required")
    return abs(t-r)/min(t,r)**2


def strict_previous(w,top,rho):
    w,top,rho=map(Q,(w,top,rho))
    if not (w>0 and top>0 and 0<rho<1):
        raise ValueError("bad ladder or event")
    while top>=w:
        top*=rho
    return top


def superperiod_min_power(rho,sigma,k,l,t0,r0,w0,p):
    """Min G(w)^p over one common geometric period [lambda*w0,w0).
    Select w0 below both initial ladder heads; k,l certify the common ratio.
    """
    rho,sigma,t0,r0,w0=map(Q,(rho,sigma,t0,r0,w0))
    if not (k>=1 and l>=1 and 0<rho<1 and 0<sigma<1 and rho**k==sigma**l
            and 0<w0<min(t0,r0) and p in (1,2)):
        raise ValueError("mismatched superperiod or boundary data")
    end=rho**k*w0
    events=set()
    for top,step in ((t0,rho),(r0,sigma)):
        event=strict_previous(w0,top,step)
        while event>=end:
            events.add(event)
            event*=step
    return min((strict_previous(w,t0,rho)/w)**p+
               (strict_previous(w,r0,sigma)/w)**p for w in events)


if __name__=="__main__":
    a=superperiod_min_power(Q(1,4),Q(1,8),3,2,1,Q(3,4),Q(1,7),1)
    print("staggered exact min G at a one-cycle event:",a)

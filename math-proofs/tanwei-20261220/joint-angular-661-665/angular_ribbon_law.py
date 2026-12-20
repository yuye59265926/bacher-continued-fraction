"""A187: exact matrix ribbon coefficients and one-dimensional angular laws."""
from fractions import Fraction as Q
from itertools import combinations
from collections import defaultdict

def ribbon_coefficient(kappa):
    """For #664, true environmental weight per unit V'' along the ribbon."""
    k=Q(kappa)
    if not 0<=k<=1:
        raise ValueError("require 0 <= kappa <= 1")
    return (1-k*k/3)/2

def joint_interval_volume(alpha,beta,q,kappa):
    """True ordinary combined matrix-weighted volume per unit dq_2."""
    a,b,k=map(Q,(alpha,beta,kappa))
    x,y=map(Q,q)
    if min(a,b)<0 or not 0<=k<=1 or x*x+y*y>1:
        raise ValueError("invalid covariances or nonnegative combination")
    return b*(2*(1-k*k/3)*a**3+4*a*a*b+2*a*b*b*(1-k*k*(x*x+y*y)))

def polygon_slope_jumps(points,a,t_min=0,t_max=None):
    """Return positive jumps of h_P(a,t)' on the specified open interval.

    Points specify P by their convex hull in the unit disk; order does
    not matter. This finite routine does not claim non-atomic coverage.
    """
    P=tuple(set(tuple(map(Q,p)) for p in points))
    a,lo=Q(a),Q(t_min)
    hi=None if t_max is None else Q(t_max)
    if a<=0 or not P or (hi is not None and lo>=hi):
        raise ValueError("invalid angle or interval")
    if any(len(p)!=2 or p[0]*p[0]+p[1]*p[1]>1 for p in P):
        raise ValueError("vertices must lie in the two-dimensional unit disk")
    L=tuple((a*x,y) for x,y in P)
    T={ (c-b)/(m-n) for (b,m),(c,n) in combinations(L,2) if m!=n }
    ret=[]
    for t in sorted(T):
        if t<=lo or (hi is not None and t>=hi):
            continue
        val=max(b+t*m for b,m in L)
        slopes=[m for b,m in L if b+t*m==val]
        jump=max(slopes)-min(slopes)
        if jump:
            ret.append((t,jump))
    return tuple(ret)

def segment_mixture_jumps(atoms,eta=1,t_min=0,t_max=None):
    """Push finite hinge generators to the angular law (up to scale eta).

    To use a geometric instance, separately bound the support radius
    by eta*sum(weight*sqrt(1+(threshold/a)^2)) <= 1.
    """
    eta,lo=Q(eta),Q(t_min)
    hi=None if t_max is None else Q(t_max)
    if eta<0 or (hi is not None and lo>=hi):
        raise ValueError("bad scale or interval")
    out=defaultdict(Q)
    for t,w in atoms:
        t,w=Q(t),Q(w)
        if w<0:
            raise ValueError("signed angular weights not allowed")
        if t>lo and (hi is None or t<hi):
            out[t]+=eta*w
    return tuple((t,w) for t,w in sorted(out.items()) if w)

if __name__=="__main__":
    assert polygon_slope_jumps(((0,0),(1,0),(0,1)),1)==((1,1),)
    assert segment_mixture_jumps(((1,1),(1,2)),Q(1,3))==((1,1),)
    assert ribbon_coefficient(1)==Q(1,3)
    print("A187 minimal true noncentral atom and prescribed-law controls: OK")

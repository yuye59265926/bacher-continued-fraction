"""Rational certificates for a small TV projection to product-Bin(2) mixtures.

Use certify(P, depth=40) on a normalized 3x3 table in row-major order.
A None result means only that the sufficient window was not certified.
Use finite_pair_gap(P,p) to audit a two-member interior mixture.
No external dependencies; all rational inputs are exact. Not a general TV SDP.
"""
from fractions import Fraction as F

OFF=(1,2,3,5,6,7)
DUAL=(F(2,7),0,0,0,1,0,0,0,F(2,7))

def probability(p):
    p=F(p)
    if not 0<=p<=1: raise ValueError("parameter outside [0,1]")
    return p

def table(P):
    P=tuple(F(x) for x in P)
    if len(P)!=9 or min(P)<0 or sum(P)!=1:
        raise ValueError("normalized nonnegative 3x3 table required")
    return P

def product(p,q):
    def b(x):
        x=probability(x)
        return ((1-x)**2,2*x*(1-x),x*x)
    return tuple(a*c for a in b(p) for c in b(q))

def tv(P,Q):
    return sum(abs(a-b) for a,b in zip(P,Q))/2

def dual(Q):
    return sum(a*b for a,b in zip(DUAL,Q))

def diag_sum(p):
    u=p*(1-p)
    return 1-4*u+6*u*u

def contact_bracket(a,depth):
    # p solves (1-p)^4 = a, with 0<p<1/2.
    lo,hi=F(0),F(1,2)
    for _ in range(depth):
        m=(lo+hi)/2
        z=(1-m)**4
        if z>a: lo=m
        elif z<a: hi=m
        else: return m,m
    return lo,hi

def certify(P,depth=40):
    """Known/isolated optima and closed-mixture witness; None is inconclusive.

    Returned single_bounds enclose minimum TV to all product parameters.
    The analytic formula is 1-delta-diag_sum(1-a**.25).
    closed_tv is exact. closed_weights multiply Q00,Q_{1/2,1/2},Q11.
    For finite logits closed_tv is the infimum, not attained in this window.
    """
    if depth<0: raise ValueError("negative bisection depth")
    P=table(P)
    a,c=P[0],P[4]
    if P[8]!=a or not F(1,16)<a<F(1,4) or c<F(1,4): return None
    lo,hi=contact_bracket(a,depth)
    b=((1-hi)**2,2*lo*(1-lo),lo**2)
    lower=tuple(x*y for x in b for y in b)
    if any(P[i]>min(lower[i],lower[8-i]) for i in OFF): return None
    gamma=F(8,7)*(1-2*a)
    weights=((1-gamma)/2,gamma,(1-gamma)/2)
    Qs=(product(0,0),product(F(1,2),F(1,2)),product(1,1))
    M=tuple(sum(w*Q[i] for w,Q in zip(weights,Qs)) for i in range(9))
    if any(P[i]>M[i] for i in OFF): return None
    assert M[0]==M[8]==a and M[4]<=c and dual(M)==F(2,7)
    closed_tv=c-gamma/4
    assert tv(P,M)==closed_tv==dual(P)-F(2,7)
    delta=sum(P[i] for i in OFF)
    return dict(a=a,delta=delta,contact=(lo,hi),
                single_bounds=(1-delta-diag_sum(lo),1-delta-diag_sum(hi)),
                closed_weights=weights,closed_mix=M,closed_tv=closed_tv)

def finite_pair_gap(P,p,depth=40):
    """The audit can be negative; positive gap_lb proves strict improvement."""
    p=probability(p)
    if p in (0,1): raise ValueError("two finite-tilt members required")
    P=table(P)
    cert=certify(P,depth)
    if cert is None: return None
    M=tuple((a+b)/2 for a,b in zip(product(p,p),product(1-p,1-p)))
    d=tv(P,M)
    return dict(pair_tv=d,gap_lb=cert['single_bounds'][0]-d)

def quadratic_target(s,t):
    """Relative log weight = log(s)(x^2+y^2)+log(t)(x-y)^2."""
    s,t=F(s),F(t)
    if not(0<s<1 and 0<t<1): raise ValueError("requires strict quadratic window")
    W=(1,2,1)
    raw=tuple(W[x+1]*W[y+1]*s**(x*x+y*y)*t**((x-y)**2)
              for x in (-1,0,1) for y in (-1,0,1))
    return tuple(y/sum(raw) for y in raw)

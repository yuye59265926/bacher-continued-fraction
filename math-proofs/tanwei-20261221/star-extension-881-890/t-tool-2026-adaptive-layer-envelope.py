"""Depth-wise optimized equal-layer tree extension in the large-branch limit.
This independent exact interval tool treats finite depth, not fitting the
quartic passage asymptotic. It also computes certified trial control ranges.
"""
from fractions import Fraction as Q
from math import isqrt


def _root(x,bits,up=False):
    s=1<<bits;n=isqrt(x.numerator*s*s//x.denominator);z=Q(n,s)
    return Q(n+1,s) if up and z*z!=x else z


def _raw(x,c):
    return c/((1-x)**2+c)-c


def _h(x,y,c):
    a0=min(x*(1-x),y*(1-y));a1=max(x*(1-x),y*(1-y))
    if x<=Q(1,2)<=y:a1=Q(1,4)
    l=max(Q(0),(c-a1)/((1-x)**2+c))
    u=min(Q(1),(c-a0)/((1-y)**2+c))
    return l,u


def trial(H,q,bits=80):
    """q is multiplier squared. Return yes/no/uncertain, reserve & h trace."""
    q=Q(q)
    if type(H) is not int or H<1 or q<=0 or type(bits) is not int or bits<2:
        raise ValueError("positive depth, squared multiplier, precision")
    if q<2:return "no",()
    if q>8:return "yes",()
    c=2/q;l=u=Q(1);trace=[];unc=False
    for k in range(1,H+1):
        controls=(Q(1),Q(1)) if k==1 else _h(l,u,c)
        a,b=_raw(l,c),_raw(u,c)
        if b<0:
            trace.append((controls,(a,b),None));return "no",tuple(trace)
        unc |= a<0
        l,u=_root(max(Q(0),a),bits),min(Q(1),_root(b,bits,True))
        trace.append((controls,(a,b),(l,u)))
    return ("uncertain" if unc else "yes"),tuple(trace)


def mirror_trial(H,q,bits=80):
    """Half-orbit verification, using the reversibility of the critical orbit."""
    q=Q(q)
    if type(H) is not int or H<1 or type(bits) is not int or bits<2:raise ValueError("bad input")
    if q<2:return "no"
    if q>=8 or H==1:return "yes"
    status,log=trial(H//2,q,bits)
    if status!="yes":return status
    l,u=log[-1][2]
    if H%2==0:a=b=Q(1,2)
    else:
        c=2/q
        p,z=_root(c,bits),_root(c,bits,True)
        a=1-_root(z-c,bits,True);b=1-_root(max(Q(0),p-c),bits)
    if l>=b:return "yes"
    if u<a:return "no"
    return "uncertain"


def bracket(H,width=Q(1,1<<26)):
    """Certified finite supremum squared, no level-weight grid search."""
    w=Q(width)
    if type(H) is not int or H<1 or w<=0:raise ValueError("bad bracket")
    if H==1:return Q(2),Q(2)
    l,u=Q(2),Q(8)
    while u-l>w:
        bits=40
        while True:
            S=[(q,mirror_trial(H,q,bits)) for q in ((2*l+u)/3,(l+2*u)/3)]
            if any(z!="uncertain" for q,z in S):break
            bits*=2
        for q,z in S:
            if z=="yes":u=min(u,q)
            if z=="no":l=max(l,q)
    return l,u


def probe_lengths(H,q,bits=80):
    """Rational approximation to a strictly failing optimal model profile.

    Verify the returned list on any intended finite-branch tree separately.
    Optimum boundary inputs can be unresolved, and are intentionally rejected.
    """
    z,T=trial(H,q,bits)
    if z!="no" or not T:raise ValueError("require strict failing root inside model interval")
    h=[(a+b)/2 for (a,b),_,_ in T];A=[Q(1)];s=Q(1)
    for x in h[1:]:
        if not 0<x<1:raise ValueError("refine the interval for strict positive lengths")
        a=s*x/(1-x);A.append(a);s+=a
    return tuple(A)+(Q(1),)*(H-len(T))

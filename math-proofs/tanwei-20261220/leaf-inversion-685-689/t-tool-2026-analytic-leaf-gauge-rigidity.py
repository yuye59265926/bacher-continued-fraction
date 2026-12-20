"""A211. Exact inverse-slope tests for the positive/zero-floor examples.

This is a finite witness tool, not a numeric rank certificate for an
arbitrary analytic roof. zero_gauge is the 2-mode nonpolygonal example.
For an arbitrary analytic roof the continuum result uses the proof.
"""
from fractions import Fraction as F
from math import log


def positive_gauge(q,r,floor=F(1,4),power=2):
    q,r,floor=map(F,(q,r,floor))
    if r<=0 or q<=r*floor or not isinstance(power,int) or power<1:
        raise ValueError("need q strictly above the positive moving floor")
    return (q/r-floor)**(-power)


def zero_gauge(q,r):
    q,r=F(q),F(r)
    if r<=0 or not 0<q<r/2:
        raise ValueError("q outside the actual zero-floor roof")
    u=q/r
    return u**-2+u**-1


def zero_roof_inverse(q,r):
    """Physical x coordinate (floating log), reciprocal true slope (exact)."""
    G=zero_gauge(q,r)
    q,r=F(q),F(r)
    s=q/r
    return float(r)*(2-float(1/s)+log(float(2*s))), G


def true_difference(gauge,r,q1,q2,N):
    q1,q2=F(q1),F(q2)
    if not q1<q2:
        raise ValueError("ordered true levels needed")
    return (F(N(q2))/gauge(q2,r)-F(N(q1))/gauge(q1,r))/6


def zero_finite_models(q):
    q=F(q)
    if not F(1,4)<=q<=F(1,3):
        raise ValueError("these are the genuine cumulative values on I only")
    return 5/q-1/q**2,F(9,2)/q-1/q**2


def zero_finite_reweight(r):
    r=F(r)
    if not 1<=r<=F(3,2):
        raise ValueError("r outside the finite counterexample interval")
    return (1+5*r)/(1+F(9,2)*r)


def matrix_rank(M):
    a=[list(map(F,row)) for row in M]
    if not a:
        return 0
    n=len(a[0])
    if any(len(row)!=n for row in a):
        raise ValueError("rectangular matrix required")
    r=0
    for j in range(n):
        p=next((p for p in range(r,len(a)) if a[p][j]),None)
        if p is None:
            continue
        a[r],a[p]=a[p],a[r]
        for i in range(r+1,len(a)):
            d=a[i][j]/a[r][j]
            for k in range(j+1,n):
                a[i][k]-=d*a[r][k]
        r+=1
    return r


def sparse_shift_examples(first,n):
    """Third scales r<=1/2, old and moved invisible thresholds for -1<x<0."""
    r=F(first)
    if not 0<r<=F(1,2) or not isinstance(n,int) or n<1:
        raise ValueError("need first scale <=1/2 and a positive step count")
    out=[]
    for _ in range(n):
        out.append((r,r*r/8,r*r/4))
        r=r**3/4
    return out


if __name__=="__main__":
    p,q=F(1,4),F(1,3)
    N=lambda x:zero_finite_models(x)[0]
    M=lambda x:zero_finite_models(x)[1]
    for r in (1,F(5,4),F(3,2)):
        assert (true_difference(zero_gauge,r,p,q,N)==
                zero_finite_reweight(r)*true_difference(zero_gauge,r,p,q,M))
    assert N(p)*M(q)!=M(p)*N(q)
    print("A211: exact rank-two finite ambiguity and true slope inverse pass")

"""Sharp one-exceptional-arm stars and additive leaf metric diagnostics.
Standard-library rational interval certificates. The common arm length is 1;
rescale the exceptional length t by the true common length before calling.
"""
from fractions import Fraction as Q
from math import isqrt


def sqrt_bounds(x,bits=80):
    x=Q(x)
    if x<0 or type(bits) is not int or bits<1:raise ValueError("invalid sqrt bracket")
    s=1<<bits;k=isqrt(x.numerator*s*s//x.denominator);a=Q(k,s)
    return a,(a if a*a==x else Q(k+1,s))


def profile(m,t,bits=80):
    """m common arms and one exceptional; tight factor for all CAT(0) targets."""
    if type(m) is not int or m<2 or type(bits) is not int or bits<1:
        raise ValueError("m>=2 and positive bits")
    t=Q(t)
    if t<=0:raise ValueError("positive exceptional arm required")
    d2=(1+t)**2;R2=2*Q(m-1,m);r2=min(R2,d2);u2=d2-r2
    if u2<=t*t*r2:
        q=(r2,r2)
        phase="clipped" if d2<R2 else "plateau"
    else:
        a,b=sqrt_bounds(u2,bits)
        c,d=sqrt_bounds(d2-t*t*r2,bits)
        q=((d2/(t*b+d))**2,(d2/(t*a+c))**2)
        phase="active"
    return {"factor_sq":q,"simplex_radius_sq":r2,"offset_sq":u2,
            "leaf_canonical_is_euclidean":d2>=R2,"phase":phase}


def canonical_test(arms):
    """Diagnostic for the full additive leaf metric d_ij=arm_i+arm_j.

    Returns squared Euclidean conditional type and an exact rational
    violated zero-sum witness when it is not Euclidean.
    """
    L=tuple(map(Q,arms));n=len(L)
    if n<2 or min(L)<=0:raise ValueError("at least two positive arms")
    e=tuple(1/x for x in L);v=sum(e);w=sum(x*x for x in e)
    p=n-v*v/w
    if p<=2:return {"euclidean":True,"projected_norm_sq":p,"zero_sum_witness":None}
    z=tuple((1-v/w*x)*x for x in e)
    value=2*p*(p-2)
    assert sum(z)==0 and value>0
    return {"euclidean":False,"projected_norm_sq":p,
            "zero_sum_witness":z,"distance_quadratic":value}


def centered_gram(arms):
    """Centered exact Gram candidate. Use canonical_test to decide PSD."""
    R=tuple(map(Q,arms));n=len(R)
    if n<2 or min(R)<=0:raise ValueError("at least two positive arms")
    T=[[Q(0) if i==j else (a+b)**2 for j,b in enumerate(R)] for i,a in enumerate(R)]
    row=[sum(p)/n for p in T];tot=sum(row)/n
    return tuple(tuple((row[i]+row[j]-tot-T[i][j])/2 for j in range(n)) for i in range(n))


def carrier_check(arms):
    """Squared slacks of the universal regular-simplex one-point carrier."""
    R=tuple(map(Q,arms));n=len(R)
    if n<2 or min(R)<=0:raise ValueError("at least two positive arms")
    return Q(2*(n-1),n),{(i,j):Q(n-2,n)*(R[i]-R[j])**2
                              for i in range(n) for j in range(i+1,n)}

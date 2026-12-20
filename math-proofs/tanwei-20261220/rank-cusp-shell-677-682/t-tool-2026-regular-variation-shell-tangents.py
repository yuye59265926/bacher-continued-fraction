"""A205: exact simplex atomic shell push-forward, index-zero/one controls,
and stable phase integration for the two-axis regular-variation example.

Keys from simplex_atomic_shell are t>=0 for the point (t,...,t);
this is not its Euclidean radius. All atomic arithmetic is rational.
Numerical phase integration takes log(1/R) directly; it never computes R.
"""
from fractions import Fraction as F
from itertools import product
from math import factorial,log,sin
from collections import defaultdict


def simplex_atomic_shell(d,curvatures):
    """curvatures = one iterable of (threshold, mass) per released slot.
    Unreleased slots are all the same simplex support. May include threshold 0
    for a genuine univariate atom, if intentionally not folded into support.
    """
    get=[[(F(t),F(w)) for t,w in M] for M in curvatures]
    if not 0<len(get)<=d or any(t<0 or w<0 for M in get for t,w in M):
        raise ValueError("require 1..d nonnegative finite atomic threshold lists")
    out=defaultdict(F)
    for choice in product(*get):
        mass=F(1,factorial(d))
        for t,w in choice:
            mass*=w
        if mass:
            out[max(t for t,w in choice)] += mass
    return dict(sorted(out.items()))


def dyadic_cumulative(r):
    """N(r) for t_n=2^-n,w_n=1/(n(n+1)), r in (0,1/2]."""
    r=F(r)
    if not 0<r<=F(1,2):
        raise ValueError("r must be in (0,1/2]")
    # Exact ceil(log2(1/r)) from integer shifts, including exact dyadic hits.
    a,b=r.numerator,r.denominator
    n=max(1,b.bit_length()-a.bit_length())
    while (a<<n)<b:
        n+=1
    while (a<<(n-1))>=b:
        n-=1
    return F(1,n)


def harmonic_cumulative(r):
    """N(r) for t_n=1/n,w_n=1/(n(n+1)), r in (0,1]."""
    r=F(r)
    if not 0<r<=1:
        raise ValueError("r must be in (0,1]")
    return F(1,(r.denominator+r.numerator-1)//r.numerator)


def oscillatory_ray_fraction(log_inv_r,n=4096):
    """Numerical N1(R)/R for k1(t)=1/2+sin(log log(1/t))/4, R<exp(-1)."""
    if log_inv_r<=1 or n<1:
        raise ValueError("require log(1/R)>1 and positive panel count")
    # t=R*s, never evaluate R. Bound s near 0: integrand in [1/4,3/4].
    return .5+.25*sum(sin(log(log_inv_r-log((i+.5)/n))) for i in range(n))/n


if __name__=="__main__":
    assert simplex_atomic_shell(2, [[(1,1),(2,2)],[(3,1),(1,1)]])=={
        F(1):F(1,2), F(2):F(1), F(3):F(3,2)}
    assert dyadic_cumulative(F(1,32))==F(1,5)
    assert harmonic_cumulative(F(5,17))==F(1,4)
    print("A205: exact simplex atoms and two cumulative laws pass")

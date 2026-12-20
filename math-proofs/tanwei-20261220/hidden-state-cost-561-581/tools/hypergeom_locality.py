"""Finite hypergeometric locality certificates and CRT budget arithmetic.

The bits of a symmetric Boolean function are counted by j. A nonnegative
r-local representation means a sum of nonnegative functions each seeing
at most r of the bits. Standard library, exact rational arithmetic.
"""
from fractions import Fraction as F
from math import comb,prod,isqrt
from itertools import combinations


def _bin(n,k):
    return comb(n,k) if 0<=k<=n else 0


def _valid(m,r):
    if type(m)!=int or type(r)!=int or not 0<=r<=m:
        raise ValueError("expected integers 0<=r<=m")


def weight(m,r,j,z):
    """Hypergeometric probability of z ones in a uniform r-subset."""
    _valid(m,r)
    if not 0<=j<=m or not 0<=z<=r:
        raise ValueError("index out of range")
    return F(_bin(j,z)*_bin(m-j,r-z),comb(m,r))


def expand(m,coeff):
    """Symmetric profile of a hypergeometric coefficient table."""
    coeff=tuple(map(F,coeff))
    if not coeff:
        raise ValueError("nonempty coefficient table required")
    r=len(coeff)-1
    _valid(m,r)
    return tuple(sum(weight(m,r,j,z)*x for z,x in enumerate(coeff))
                 for j in range(m+1))


def invert(profile,r):
    """Unique r-local signed symmetric table or error if outside the span."""
    h=tuple(map(F,profile))
    m=len(h)-1
    _valid(m,r)
    a=[]
    for j in range(r+1):
        a.append((h[j]-sum(weight(m,r,j,z)*x for z,x in enumerate(a)))/
                 weight(m,r,j,j))
    if expand(m,a)!=h:
        raise ValueError("profile outside r-local linear span")
    return tuple(a)


def quadratic(m,eps):
    if type(m)!=int or m<2 or F(eps)<=0:
        raise ValueError("expected integer m>=2 and positive epsilon")
    return tuple(F(eps)+(j-1)**2 for j in range(m+1))


def arity_threshold(m,r):
    _valid(m,r)
    if r<2:
        raise ValueError("quadratic requires r>=2")
    return F(m,r)-1


def arity_minimum(m,eps):
    eps=F(eps)
    quadratic(m,eps)
    a=F(m)/(1+eps)
    return max(2,-((-a.numerator)//a.denominator))


def optimum(m,r,eps):
    """Exact optimal uniform relative fit for (j-1)^2+eps, 0<eps<=1."""
    eps=F(eps)
    h=quadratic(m,eps)
    _valid(m,r)
    if r<2 or eps>1:
        raise ValueError("closed-form approximation needs r>=2, epsilon<=1")
    gap=F(m-r)-r*eps
    E=max(F(0),gap/(F(m-r)+(2*m-r)*eps))
    f=tuple((1-E)*x+2*E*eps*j for j,x in enumerate(h))
    coeff=invert(f,r)
    if min(coeff)<0 or max(abs(a/b-1) for a,b in zip(f,h))!=E:
        raise ArithmeticError("incorrect certificate")
    return E,f,coeff


def primes_input(primes):
    ps=tuple(sorted(primes))
    if len(ps)<2 or len(set(ps))!=len(ps) or any(
        type(x)!=int or x<2 or any(x%d==0 for d in range(2,isqrt(x)+1))
        for x in ps
    ):
        raise ValueError("need distinct primes")
    return ps


def size_sum(primes,r):
    """Sum of products of the r-element prime subsets (elementary symmetric)."""
    ps=primes_input(primes)
    _valid(len(ps),r)
    a=[1]+[0]*r
    for p in ps:
        for j in range(r,0,-1):
            a[j]+=p*a[j-1]
    return a[-1]


def budget_window(primes,r):
    """Inclusive budgets where the exact r-relative formula is supported."""
    ps=primes_input(primes)
    _valid(len(ps),r)
    if not 2<=r<len(ps):
        raise ValueError("expected 2<=r<m")
    return size_sum(ps,r)+1,prod(ps[:r+1])-1


def threshold_minimum(primes):
    """At epsilon=1/(m-1): exact positive trace and stationary HMM dimensions."""
    ps=primes_input(primes)
    if len(ps)<3:
        raise ValueError("expected m>=3")
    q=prod(ps)
    trace=min(q,sum(q//p for p in ps))
    return F(1,len(ps)-1),trace,trace+1


def periodic_components(primes,coeff):
    """Yield per-subset compressed CRT table, iterable at caller's discretion.

    Each output is (subset_of_primes, period, amplitudes_by_local_count).
    To read its value at n use amplitudes[sum(n%p==0 for p in subset)].
    No loop of length equal to the product of all primes.
    """
    ps=primes_input(primes)
    a=tuple(map(F,coeff))
    if not a or min(a)<0:
        raise ValueError("need nonnegative nonempty hypergeometric table")
    r=len(a)-1
    _valid(len(ps),r)
    scale=comb(len(ps),r)
    a=tuple(x/scale for x in a)
    for subset in combinations(ps,r):
        yield subset,prod(subset),a


def main():
    ps=(23,29,31,37)
    for r in (2,3):
        E,f,a=optimum(len(ps),r,F(1,4))
        print("arity",r,"budget window",budget_window(ps,r),"exact relative error",E)
    e,C,N=threshold_minimum(ps)
    print("edge",e,"minimum HMM",N,"versus below edge",1+prod(ps))


if __name__=="__main__":
    main()

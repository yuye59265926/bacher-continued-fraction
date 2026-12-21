"""A318: adaptive spectral rounding and near-pair conditioning certificates.

Exact standard-library arithmetic for rational eigenvalue lists and frames.
Adaptive here refers to the mathematical rounding grid, NOT adaptive probing.
The Borsuk-Ulam root-existence step is a theorem, not a numerical root solver.
"""
from fractions import Fraction as F
from math import isqrt, sqrt
from itertools import combinations


def labels(values,r):
    """Symmetric labelled grid: low uniform knots plus the high observed ones."""
    v=tuple(map(F,values))
    if not v or type(r) is not int or not 1<=r<len(v):
        raise ValueError("1<=r<n and nonempty rational eigenvalue list required")
    high=r//3
    low=r-high
    mag=sorted(map(abs,v))
    T=mag[len(v)-high-1]
    positive=tuple(T*j/low for j in range(1,low+1))+(tuple(mag[-high:]) if high else ())
    return (F(0),)+positive+tuple(-x for x in positive), (high,low,T)


def _weights(x,grid,slack):
    d=[abs(x-y) for y in grid]
    a=min(d)
    v=[max(F(0),a+slack-y) for y in d]
    Z=sum(v)
    return [z/Z for z in v]


def rounded_certificate(values,r,slack=None):
    """Check exact/near equality of the adaptive rounded reflected histograms.

    A total variation discrepancy STRICTLY below 1/n still certifies
    a full close matching for the equal-mass lists. For supplied exact
    eigenvalues the sorted pairing error itself is also returned.
    Repeated grid labels and eigenvalues are interpreted as labelled slots.
    """
    v=tuple(map(F,values))
    g,(h,L,T)=labels(v,r)
    if slack is None:
        # A safe rational slack for unit-Frobenius input.
        slack=F(1,2*L*isqrt(h+1))
    else:
        slack=F(slack)
    if slack<=0:
        raise ValueError("strictly positive slack required")
    N=len(v)
    mass=[F(0)]*len(g)
    max_move=F(0)
    for x in v:
        w=_weights(x,g,slack)
        for i,y in enumerate(w):
            mass[i]+=y/N
            if y:
                max_move=max(max_move,abs(g[i]-x))
    sig=tuple(mass[i]-mass[r+i] for i in range(1,r+1))
    tv=sum(map(abs,sig))
    out=reflection_pair(v)
    return {"grid":g,"low_threshold":T,"high":h,"low":L,
            "signature":sig,"tv":tv,"max_round_move":max_move,
            "pairing_bound":2*max_move if tv<F(1,N) else None,**out}


def reflection_pair(values):
    """Same eigenbasis paired-spectrum projection, rational for rational input."""
    v=tuple(sorted(map(F,values)))
    reflected=tuple(-x for x in reversed(v))
    u=tuple((a+b)/2 for a,b in zip(v,reflected))
    e=tuple(a-b for a,b in zip(v,u))
    return {"paired":u,"same_basis_op_correction":max(map(abs,e),default=F(0)),
            "same_basis_F_correction_squared":sum(x*x for x in e)}


def obstruction_budget(n,count):
    """Rational sufficient conditioning lower bound for a fixed list of count probes.

    Unit-norm positive rank-one update and baseline spectrum {0,2}.
    Returns None once the elementary kernel dimension no longer supplies
    enough tests, or the displayed conservative correction is too large.
    """
    if type(n) is not int or n<2 or type(count) is not int or count<0:
        raise ValueError("dimension >=2 and finite nonnegative probe count required")
    r=min(n-1,n*(n+1)//2-count-1)
    if r<1:
        return None
    h=r//3;L=r-h
    eta=F(1,L*isqrt(h+1))
    eps2=n*eta*eta
    return {"tests":r,"high":h,"low":L,"op_correction_upper":eta,
            "F_correction_squared_upper":eps2,
            "true_spectral_difference_upper":2*eta,
            "F_separation_at_least_one":eps2<=F(1,4),
            "inverse_lipschitz_lower":1/(2*eta) if eps2<=F(1,4) else None}


def spectrum_two_band(n,k,q):
    """Actual spectrum of 2P+ww^T for one quadratic weight q=||Pw||^2."""
    if not 1<=k<n or not 0<=q<=1:
        raise ValueError("nontrivial rank and unit-vector weight in [0,1]")
    root=sqrt(1+8*float(q))
    return (0.,)*(n-k-1)+((3-root)/2,)+(2.,)*(k-1)+((3+root)/2,)


def _odd_primes(k,start):
    out=[]
    j=max(3,start)|1
    while len(out)<k:
        if all(j%p for p in range(3,isqrt(j)+1,2)):
            out.append(j)
        j+=2
    return out


def explicit_even_fixture(n):
    """Examples with exact paired correction and small true spectral response.

    Alternate block weights ((p+1)/p)^2, where p are distinct odd primes
    at least n. Their multiplicative independence follows by looking at
    the largest denominator prime with nonzero exponent. This is only
    an example, not how the universal Borsuk-Ulam witness is computed.
    """
    if type(n) is not int or n<6 or n%2:
        raise ValueError("even n>=6 for the explicit two-flip fixture")
    k=n//2
    s=tuple(F(p+1,p) for p in _odd_primes(k,n))
    u=tuple(x for r in s for x in (F(1),r))
    h=F(1,2*(isqrt(n)+1))
    v=tuple(x for r in s for x in (r*r*h,-h))
    z=tuple(x for r in s for x in (h*(1+r*r)/2,-h*(1+r*r)/2))
    sign=(u,)+tuple(tuple(-x if i in S else x for i,x in enumerate(u))
                     for S in combinations(range(n),2))
    extra=[]
    for j,r in enumerate(s[:-1]):
        x=[F(0)]*n
        x[2*j]=F(1);x[2*j+1]=r
        extra.append(tuple(x))
    vs=sign+tuple(extra)
    return {"frame":vs,"kernel_diagonal":v,"paired_diagonal":z,
            "F_separation_sq_for_2P":4*sum(x*x for x in z),
            "op_correction":max(abs(x-y) for x,y in zip(v,z))}


if __name__=="__main__":
    n=200
    print(obstruction_budget(n,n*n//2))
    print("explicit 20-dimensional correction",explicit_even_fixture(20)["op_correction"])

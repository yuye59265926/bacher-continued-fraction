"""A141 rational rank and small-ball budgets for finite linear projections.

This constructs a polynomial multiplier having exact zeros on rational linear
subspaces; it does not numerically implement the Hermite support patch or a
Wasserstein reconstruction. Full polynomial matrices can grow rapidly.
"""
from fractions import Fraction as F
from math import comb


def rank_budget(dimension,projection_dimension,degree,views):
    """Parameters after discarding the constant coefficient."""
    d,k,n,m=dimension,projection_dimension,degree,views
    if not all(isinstance(v,int) for v in (d,k,n,m)) or not (1<=k<d and n>=1 and m>=0):
        raise ValueError("need 1<=k<d, positive degree, nonnegative views")
    D=comb(d+n,d)-1
    b=comb(k+n,k)-1
    return D,b,max(0,D-m*b)


def degree_for_half(dimension,projection_dimension,views):
    """Smallest degree for which the raw dimension count leaves at least half."""
    def enough(n):
        D,b,_=rank_budget(dimension,projection_dimension,n,views)
        return 2*views*b<=D
    hi=1
    while not enough(hi):
        hi*=2
    lo=0
    while hi-lo>1:
        mid=(hi+lo)//2
        if enough(mid):
            hi=mid
        else:
            lo=mid
    return hi


def _compositions(j,d):
    if d==1:
        yield (j,)
    else:
        for k in range(j+1):
            for t in _compositions(j-k,d-1):
                yield (k,)+t


def _basis(d,n):
    return [a for j in range(1,n+1) for a in _compositions(j,d)]


def _linear_product(exponents,B):
    k=len(B[0])
    V={(0,)*k:F(1)}
    for i,n in enumerate(exponents):
        for _ in range(n):
            T={}
            for a,x in V.items():
                for j,y in enumerate(B[i]):
                    if y:
                        u=a[:j]+(a[j]+1,)+a[j+1:]
                        T[u]=T.get(u,F(0))+x*y
            V={a:x for a,x in T.items() if x}
    return V


def rational_projection_kernel(bases, degree):
    """One exact nonzero formal multiplier Q, Q(0)=0, zero on all spans.

    bases: each plane given as a d-by-k matrix of column directions,
    represented by its rows. For certified dimension k provide full column
    rank matrices (not needed for the containment calculation itself).
    Returns exponent->coefficient, or {} when this degree has no null vector.
    """
    B=[[tuple(map(F,row)) for row in A] for A in bases]
    if not B or not B[0] or not B[0][0]:
        raise ValueError("need at least one nonempty plane matrix")
    d,k=len(B[0]),len(B[0][0])
    rank_budget(d,k,degree,len(B))
    if any(len(A)!=d or any(len(row)!=k for row in A) for A in B):
        raise ValueError("all plane bases must have the same dimensions")
    left,right=_basis(d,degree),_basis(k,degree)
    R=[]
    for A in B:
        cols=[_linear_product(a,A) for a in left]
        R+=[[j.get(b,F(0)) for j in cols] for b in right]
    piv=[]
    for c in range(len(left)):
        i=len(piv)
        row=next((j for j in range(i,len(R)) if R[j][c]),None)
        if row is None:
            continue
        R[i],R[row]=R[row],R[i]
        v=R[i][c]
        R[i]=[x/v for x in R[i]]
        for j in range(len(R)):
            if j!=i and R[j][c]:
                v=R[j][c]
                R[j]=[x-v*y for x,y in zip(R[j],R[i])]
        piv.append(c)
        if len(piv)==len(R):
            break
    free=next((j for j in range(len(left)) if j not in piv),None)
    if free is None:
        return {}
    ans={left[free]:F(1)}
    for j,c in enumerate(piv):
        if R[j][free]:
            ans[left[c]]=-R[j][free]
    return ans


def posterior_ball_bound(total_dimension,remaining_dimension,radius):
    """Rational upper for Gaussian mass of any such Euclidean ball.

    Conditional residual has independent variance 1/total_dimension per
    coordinate on its remaining subspace. Radius is in coefficient L2.
    No division by the density-window event probability is performed here.
    """
    D,h,r=total_dimension,remaining_dimension,F(radius)
    if not all(isinstance(x,int) for x in (D,h)) or not (1<=h<=D and r>=0):
        raise ValueError("require 1<=remaining dimension<=total dimension and r>=0")
    if not r:
        return F(0)
    base=3*D*r*r/h
    if base>=1:
        return F(1)
    return base**(h//2)

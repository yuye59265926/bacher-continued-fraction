"""Small-ball certificate for uniform cube + exact adaptive linear queries.

The probability bound is for a success set of l1 diameter <= radius*n in
each final transcript, with n input coordinates and k queries. It accepts
arbitrary measurable feedback. Squared bounds are exact rational.
"""
from fractions import Fraction as F
from math import factorial,comb
from itertools import combinations


def smallball_sq_bound(n,k,radius):
    if (not isinstance(n,int) or n<1 or not isinstance(k,int)
        or not 0<=k<n):
        raise ValueError("need n>=1 and 0<=k<n")
    r=F(radius)
    if r<0:
        raise ValueError("need nonnegative radius")
    d=n-k
    Y=F(1) if not k else F(24*n,k)**k
    section=F((2*r*n)**d,factorial(d))
    return min(F(1),F(comb(n,d),2**(2*n))*Y*section**2)


def half_budget_sq_bound(k,radius):
    """Sharper of the exact volume upper bound and its simple (42r)^k cap."""
    if not isinstance(k,int) or k<1:
        raise ValueError("need positive integer k")
    r=F(radius)
    return min(smallball_sq_bound(2*k,k,r),(42*r)**(2*k))


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def orthogonal_transcript(rows):
    """Unnormalized rational Gram-Schmidt and exact transcript transforms.

    For each independent transformed row returns (row, coefficients,
    norm_squared); its signed answer is coefficients dot raw_answers.
    Dependent rows are omitted. Coefficients beyond the used prefix are zero.
    """
    A=[tuple(map(F,row)) for row in rows]
    if A and any(len(row)!=len(A[0]) for row in A):
        raise ValueError("inconsistent rows")
    out=[]
    for i,r in enumerate(A):
        c=tuple(F(j==i) for j in range(len(A)))
        for v,z,n in out:
            k=dot(r,v)/n
            r=tuple(a-k*b for a,b in zip(r,v))
            c=tuple(a-k*b for a,b in zip(c,z))
        n=dot(r,r)
        if n:
            out.append((r,c,n))
    return tuple(out)


def determinant(A):
    T=[list(map(F,r)) for r in A]
    n=len(T)
    if any(len(r)!=n for r in T):
        raise ValueError("square matrix required")
    det=F(1)
    for j in range(n):
        u=next((i for i in range(j,n) if T[i][j]),None)
        if u is None:
            return F(0)
        if u!=j:
            T[u],T[j]=T[j],T[u]
            det=-det
        p=T[j][j]
        det*=p
        for h in range(j+1,n):
            k=T[h][j]/p
            for q in range(j+1,n):
                T[h][q]-=k*T[j][q]
    return det


def section_minor(basis):
    """Pick the best coordinate minor for the subspace spanned by a basis.

    Returns (coordinate tuple, squared Euclidean Jacobian). Arbitrary
    independent rational basis vectors as rows, not necessarily orthogonal.
    Exhaustive in the number of coordinate minors, intended for certificates.
    """
    A=[tuple(map(F,row)) for row in basis]
    if not A or any(len(row)!=len(A[0]) for row in A):
        raise ValueError("nonempty common ambient dimension required")
    n,d=len(A[0]),len(A)
    gram=determinant([[dot(a,b) for b in A] for a in A])
    if gram<=0:
        raise ValueError("the basis must be independent")
    J,M=max(((J,determinant([[a[j] for j in J] for a in A])**2)
             for J in combinations(range(n),d)),key=lambda x:x[1])
    val=M/gram
    assert val>=F(1,comb(n,d))
    return J,val

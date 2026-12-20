"""A201: exact transverse weights for rank-one Hessian slots.

wedge_squared returns the square of the true summed-gradient area factor
in a chart whose input rows are the individual gradient-curve derivatives.
For positive curvature matrices outside the rank-one model,
psd_transverse_coefficient computes the coefficient in the domination
formula but does not certify PSD or a true affine foliation.
The example functions refer to the x,z>0 overlapping Euclidean norms.
"""
from fractions import Fraction as F
from itertools import combinations
from math import sqrt


def determinant(matrix):
    n=len(matrix)
    if any(len(row)!=n for row in matrix):
        raise ValueError("square matrix required")
    a=[[F(x) for x in row] for row in matrix]
    out=F(1)
    for j in range(n):
        k=next((k for k in range(j,n) if a[k][j]),None)
        if k is None:
            return F(0)
        if k!=j:
            a[k],a[j]=a[j],a[k]
            out=-out
        d=a[j][j]
        out*=d
        for k in range(j+1,n):
            p=a[k][j]/d
            for h in range(j+1,n):
                a[k][h]-=p*a[j][h]
    return out


def wedge_squared(*vectors):
    if not vectors or any(len(v)!=len(vectors[0]) for v in vectors):
        raise ValueError("nonempty vectors of common dimension required")
    rows=[list(map(F,v)) for v in vectors]
    return determinant([[sum(x*y for x,y in zip(a,b)) for b in rows] for a in rows])


def psd_transverse_coefficient(*slots):
    """[t1...tr] det(I+sum(t_i H_i)), with exact rational arithmetic."""
    if not slots:
        raise ValueError("at least one slot required")
    d=len(slots[0])
    r=len(slots)
    if r>d or any(len(H)!=d or any(len(row)!=d for row in H) for H in slots):
        raise ValueError("require r<=d square matrices of size d")
    ans=F(0)
    for I in combinations(range(d),r):
        for k in range(1,r+1):
            for J in combinations(slots,k):
                ans+=(-1)**(r-k)*determinant([[sum(H[i][j] for H in J) for j in I] for i in I])
    return ans


def leaf_weight_squared(s,u):
    return wedge_squared((1,-F(s),0,0),(0,-F(u),1,0))


def smooth_overlap_density(x,y,z):
    if x<=0 or z<=0:
        raise ValueError("example requires x,z>0")
    return y*y*(x*x+y*y+z*z)/(24*(x*x+y*y)**1.5*(y*y+z*z)**1.5)


def true_hinge_rect_mass(b,lo=1.0,hi=2.0):
    """Actual H4 for |y-b|, over lo<x,z<hi and unit t-window.
    Uses rationalization for small b; no cancellation or collapsed support claim.
    """
    if not 0<lo<hi:
        raise ValueError("require positive ordered square")
    ra,rb=sqrt(lo*lo+b*b),sqrt(hi*hi+b*b)
    diff=b*b*(hi*hi-lo*lo)/((hi*ra+lo*rb)*ra*rb)
    return diff*diff/12


if __name__=="__main__":
    a,b,c,d=(leaf_weight_squared(s,u) for s,u in ((1,1),(1,2),(2,1),(2,2)))
    assert (a,b,c,d)==(3,6,6,9) and a*d!=b*c
    assert smooth_overlap_density(2,0,3)==true_hinge_rect_mass(0)==0
    assert 0<true_hinge_rect_mass(1)
    print("A201: exact nonproduct weights and true hinge/dependence controls pass")

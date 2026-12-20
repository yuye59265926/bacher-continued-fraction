"""A170: density at a transverse intersection of convex level hinges.

Rational chart tangent columns, level normal columns and Hessians of
the non-hinge slots. Returns density relative to chart-coordinate volume,
not to Euclidean area. Does not infer existence of the level chart,
convexity of a nonlinear formula, or scalar curvature support.
Dependency: A156 for exact PSD inertia.
"""
from itertools import combinations
from math import factorial
from fractions import Fraction as Q
from curved_contact_bridge import inertia


def det(M):
    A=[list(map(Q,r)) for r in M]
    n=len(A)
    if any(len(r)!=n for r in A):
        raise ValueError("not square")
    val=Q(1)
    for i in range(n):
        k=next((j for j in range(i,n) if A[j][i]),None)
        if k is None:
            return Q(0)
        if k!=i:
            A[i],A[k]=A[k],A[i]
            val=-val
        val*=A[i][i]
        for j in range(i+1,n):
            a=A[j][i]/A[i][i]
            for l in range(i,n):
                A[j][l]-=a*A[i][l]
    return val


def mixed_det(mats):
    k=len(mats)
    if not k:
        return Q(1)
    value=Q(0)
    for m in range(k+1):
        for ids in combinations(range(k),m):
            value+=(-1)**(k-m)*det([[sum(mats[i][j][l] for i in ids)
                                    for l in range(k)] for j in range(k)])
    return value/factorial(k)


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def level_density(tangent_columns, normal_columns, ordinary_hessians):
    """Return exact density factor for unweighted (u_j-t_j)_+ hinges.

    Tangent columns span a chart differential and must annihilate the
    normal columns.  There must be k=d-m ordinary PSD Hessians.
    """
    Qs=[tuple(map(Q,v)) for v in tangent_columns]
    Ns=[tuple(map(Q,v)) for v in normal_columns]
    k,m=len(Qs),len(Ns)
    d=k+m
    Hs=[[tuple(map(Q,row)) for row in A] for A in ordinary_hessians]
    if d<1 or len(Hs)!=k or any(len(v)!=d for v in Qs+Ns):
        raise ValueError("dimension or ordinary slot count")
    if any(dot(v,w) for v in Qs for w in Ns):
        raise ValueError("chart tangent does not annihilate level normals")
    J=abs(det(Qs+Ns))
    if not J:
        raise ValueError("nontransverse chart")
    gram=det([[dot(a,b) for b in Qs] for a in Qs])
    if not gram:
        raise ValueError("tangent frame rank")
    blocks=[]
    for H in Hs:
        if len(H)!=d or inertia(H)[1]:
            raise ValueError("ordinary Hessian not PSD")
        blocks.append([[sum(v[i]*H[i][j]*w[j] for i in range(d) for j in range(d))
                        for w in Qs] for v in Qs])
    D=mixed_det(blocks)
    return {"density":Q(factorial(k),factorial(d))*J*D/gram,
            "tangent_mixed_det":D,"chart_det":J,"tangent_gram_det":gram}


if __name__=="__main__":
    ex,ey=(1,0),(0,1)
    assert level_density([ey],[ex],[[[0,0],[0,2]]])["density"]==1
    print("A170 minimal example OK")


"""A171: finite exact search on a polynomial chart of a FIXED level.

Input: k symmetric k-by-k polynomial tangent blocks, their chart center
and a rational nonzero stepsize. Polynomials are {multiindex: coefficient}.
The sampled simplex must lie within the chart and the blocks must be
true projected Hessians there; not verified geometrically.
Dependencies: A156 inertia, A170 mixed_det.
"""
from fractions import Fraction as Q
from itertools import product
from math import comb
from curved_contact_bridge import inertia
from transverse_level_density import mixed_det


def multi_indices(m, D):
    """Enumerate nonnegative m-indices with total degree <= D."""
    if m==0:
        yield ()
        return
    for i in range(D+1):
        for tail in multi_indices(m-1,D-i):
            yield (i,)+tail


def pvalue(poly,z):
    total=Q(0)
    for e,c0 in poly.items():
        c=Q(c0)
        for x,k in zip(z,e):
            c*=x**k
        total+=c
    return total


def fixed_level_search(blocks,center,step):
    """Find a positive mixed determinant or certify its polynomial zero.

    Coefficient arrays are rational. Only zero of the actual input
    polynomial follows, not absence of nearby mixed mass elsewhere.
    """
    k=len(blocks)
    center=tuple(map(Q,center))
    m=len(center)
    step=Q(step)
    if step<=0:
        raise ValueError("positive stepsize required")
    A=[]
    for matrix in blocks:
        if len(matrix)!=k or any(len(row)!=k for row in matrix):
            raise ValueError("need k symmetric k-by-k blocks")
        T=[]
        for row in matrix:
            out=[]
            for p in row:
                if any(len(e)!=m or any(not isinstance(a,int) or a<0 for a in e)
                       for e in p):
                    raise ValueError("invalid polynomial exponents")
                out.append({tuple(e):Q(c) for e,c in p.items() if Q(c)})
            T.append(out)
        if any(T[i][j]!=T[j][i] for i in range(k) for j in range(i)):
            raise ValueError("nonsymmetric polynomial block")
        A.append(T)
    D=sum(max((sum(e) for row in M for p in row for e in p),default=0) for M in A)
    checked=0
    for a in multi_indices(m,D):
        z=tuple(x+step*i for x,i in zip(center,a))
        evaluated=[[[pvalue(p,z) for p in row] for row in M] for M in A]
        checked+=1
        if any(inertia(M)[1] for M in evaluated):
            raise ValueError("a sampled block is not PSD")
        val=mixed_det(evaluated)
        if val>0:
            return {"status":"positive","point":z,"mixed_det":val,
                    "degree_bound":D,"checked":checked,
                    "simplex_size":comb(D+m,m)}
    return {"status":"identically_zero","degree_bound":D,"checked":checked,
            "simplex_size":comb(D+m,m)}


if __name__=="__main__":
    assert fixed_level_search([[ [{(2,):3}] ]],(0,),Q(1,8))["mixed_det"]==Q(3,64)
    print("A171 minimal example OK")


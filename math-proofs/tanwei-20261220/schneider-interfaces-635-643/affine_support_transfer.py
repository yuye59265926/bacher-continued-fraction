"""Exact small checks for affine-segment support transfer (#635).
Python stdlib; A156 curved_contact_bridge and A157 shared_shear_bridge.
Does not detect analytic affine compatibility from a point sample.
"""
from fractions import Fraction as Q
from itertools import combinations
from math import comb
from curved_contact_bridge import basis, hall_deficits
from shared_shear_bridge import mixed_discriminant


def envelope_direction(samples, x, epsilon):
    """1D sampled convex envelope of f-epsilon*g at x, and its right loss slope.

    samples is a grid of (location, f, g) rational triples with x in the grid
    and convex f samples. Both the minimum and all zero-Jensen chords are
    evaluated exactly. This is a finite grid, not the continuum envelope.
    """
    rows=sorted(tuple(map(Q,a)) for a in samples)
    x,ep=Q(x),Q(epsilon)
    if ep<=0 or len({a[0] for a in rows})!=len(rows):
        raise ValueError("need positive epsilon and distinct abscissae")
    R={s:(f,g) for s,f,g in rows}
    if x not in R:
        raise ValueError("x must be on grid")
    f0,g0=R[x]
    if any((f1-f0_)*(x2-x1)>(f2-f1)*(x1-x0)
           for (x0,f0_,_),(x1,f1,_),(x2,f2,_) in zip(rows,rows[1:],rows[2:])):
        raise ValueError("f samples not convex")
    cap=f0-ep*g0
    limit=g0
    for (a,fa,ga),(b,fb,gb) in combinations(rows,2):
        if not a<x<b:
            continue
        w=(x-a)/(b-a)
        fy=fa+w*(fb-fa)
        gy=ga+w*(gb-ga)
        cap=min(cap,fy-ep*gy)
        if fy==f0:
            limit=max(limit,gy)
    return dict(envelope=cap,loss=(f0-cap)/ep,compatible_at_grid_point=(limit==g0),
                limiting_loss=limit)


def perspective_data(A,c,den,b0,x):
    """For U=A x+c and b=b0+den·x>0, return exact ratio/differential/Hessian.

    The comparator is b*|U/b|^2/2; the given original strict convex perspective
    has the same affine segments, regardless of differentiability of psi.
    """
    A=tuple(tuple(map(Q,row)) for row in A)
    c,den,x=(tuple(map(Q,v)) for v in (c,den,x))
    d=len(x)
    if len(c)!=len(A) or len(den)!=d or any(len(row)!=d for row in A):
        raise ValueError("dimension mismatch")
    b=Q(b0)+sum(x*y for x,y in zip(den,x))
    if b<=0:
        raise ValueError("nonpositive denominator")
    z=tuple((a+sum(u*v for u,v in zip(row,x)))/b for a,row in zip(c,A))
    J=tuple(tuple((a-r*d0)/b for a,d0 in zip(row,den)) for row,r in zip(A,z))
    H=tuple(tuple(b*sum((row[i]*row[j] for row in J),Q(0)) for j in range(d)) for i in range(d))
    return dict(ratio=z,jacobian=J,hessian=H,normal_span=basis(J),denominator=b)


def normal_hall_subsets(spaces,q):
    """Slots J of size q whose prescribed normal subspaces have full Hall."""
    if not 1<=q<=len(spaces):
        raise ValueError("wrong normal dimension")
    V=tuple(tuple(tuple(map(Q,v)) for v in s) for s in spaces)
    if any(len(v)!=q for s in V for v in s):
        raise ValueError("normal vectors have the wrong dimension")
    return tuple(J for J in combinations(range(len(V)),q) if not hall_deficits(tuple(V[i] for i in J)))


def two_block_discriminant(tangent,normal):
    """Exact mixed discriminant of block diagonal slots B_i ⊕ N_i."""
    B,N=tuple(tangent),tuple(normal)
    d=len(B)
    if not d or len(N)!=d:
        raise ValueError("family sizes differ")
    q=len(N[0])
    if not 1<=q<d or any(len(A)!=q for A in N) or any(len(A)!=d-q for A in B):
        raise ValueError("wrong block dimensions")
    return sum((mixed_discriminant(tuple(N[i] for i in J))*
                mixed_discriminant(tuple(B[i] for i in range(d) if i not in J))
                for J in combinations(range(d),q)),Q(0))/comb(d,q)

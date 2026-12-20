"""A178: retained joint slope fibers and curved shared-shift measure weights.

Exact rational arithmetic. shift_terms uses the A174 regular-cell geometry
only: it returns ordinary TRACE combinations and scalar coefficients,
NOT derivatives, nor actual lower-dimensional MA evaluations. The supplied
phases a_i+p.G must be convex. A167 for planar hull, A174 for cells.
"""
from fractions import Fraction as Q
from itertools import combinations
from math import factorial, prod
from cap_gauge_certificate import hull
from stratum_mixed_cells import regular_cells


def shift_terms(points,heights):
    """Squarefree measure terms (normal slots, ordinary labeled slopes, factor)."""
    P=tuple(tuple(tuple(map(Q,v)) for v in row) for row in points)
    d=len(P)
    if d<1 or any(not row or len(set(row))!=len(row) for row in P):
        raise ValueError("require nonempty point configuration per slot")
    m=len(P[0][0])
    if m>d or any(len(v)!=m for row in P for v in row):
        raise ValueError("inconsistent normal dimension")
    k=d-m
    terms=[]
    for face,J in regular_cells(P,heights,m):
        if any(len(s)>2 for s in face):
            continue
        I=tuple(i for i,s in enumerate(face) if len(s)==2)
        R=tuple((i,P[i][s[0]]) for i,s in enumerate(face) if len(s)==1)
        terms.append((I,R,Q(factorial(k),factorial(d))*J))
    return tuple(terms)


def interval_shift_terms(widths):
    """For P_i=[0,b_i], list (g repetition, base-trace slots, factor)."""
    B=tuple(map(Q,widths))
    d=len(B)
    if not d or any(x<0 for x in B):
        raise ValueError("need nonnegative widths")
    ans=[]
    for r in range(1,d+1):
        for I in combinations(range(d),r):
            p=prod(B[i] for i in I)
            if p:
                ans.append((r-1,tuple(j for j in range(d) if j not in I),p/d))
    return tuple(ans)


def joint_section_2d(points,t):
    """q-interval of the TRUE joint (q,t) polygon at fixed normal slope t."""
    P=tuple(tuple(map(Q,v)) for v in points)
    t=Q(t)
    if not P or any(len(v)!=2 for v in P):
        raise ValueError("need finite (q,t) configurations")
    P=hull(P)
    values=[q for q,z in P if z==t]
    for (a,u),(b,v) in zip(P,P[1:]+P[:1]):
        if min(u,v)<t<max(u,v):
            values.append(a+(b-a)*(t-u)/(v-u))
    if not values:
        return None
    return min(values),max(values)


def joint_area_by_sections(points):
    """Integrate exact piecewise affine slice length of a planar slope body."""
    P=tuple(tuple(map(Q,v)) for v in points)
    if not P or any(len(v)!=2 for v in P):
        raise ValueError("need finite (q,t) configurations")
    z=sorted({t for q,t in P})
    out=Q(0)
    for a,b in zip(z,z[1:]):
        x,y=joint_section_2d(P,a)
        u,v=joint_section_2d(P,b)
        out+=(b-a)*(y-x+v-u)/2
    return out

"""A177: exact affine-stratum factor and normal-segment certificates.

P_i are normal slope polytopes on a genuinely affine common trace plane.
This arithmetic does not prove actual trace affinity or slope membership.
Normalized mixed volumes for dimensions <=3; segment factors in any dimension.
A167 polygon hull/area and A170 exact determinant. Uses orthonormal charts.
"""
from fractions import Fraction as Q
from itertools import combinations, product
from math import factorial
from cap_gauge_certificate import hull, area
from transverse_level_density import det


def sum_vec(a,b):
    return tuple(x+y for x,y in zip(a,b))


def diff(a,b):
    return tuple(x-y for x,y in zip(a,b))


def dot(a,b):
    return sum((x*y for x,y in zip(a,b)),Q(0))


def cross3(a,b):
    return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])


def pts(points,n):
    C=tuple(sorted({tuple(map(Q,v)) for v in points}))
    if not C or any(len(v)!=n for v in C):
        raise ValueError("need nonempty configuration in specified dimension")
    return C


def volume_points(points,n):
    C=pts(points,n)
    if n==0:
        return Q(1)
    if n==1:
        return C[-1][0]-C[0][0]
    if n==2:
        return area(hull(C))
    if n!=3:
        raise ValueError("exact hull volume implemented only through dimension 3")
    if len(C)<4 or not any(det([diff(C[j],C[0]) for j in I]) for I in combinations(range(1,len(C)),3)):
        return Q(0)
    center=tuple(sum(p[j] for p in C)/len(C) for j in range(3))
    facets={}
    for a,b,c in combinations(C,3):
        u=cross3(diff(b,a),diff(c,a))
        if not any(u):
            continue
        val=tuple(dot(u,diff(p,a)) for p in C)
        if min(val)<0<max(val):
            continue
        face=tuple(i for i,x in enumerate(val) if not x)
        if face not in facets:
            facets[face]=next(j for j,x in enumerate(u) if x)
    ans=Q(0)
    for I,drop in facets.items():
        slab={C[i][:drop]+C[i][drop+1:]:C[i] for i in I}
        ring=[slab[p] for p in hull(slab)]
        a=diff(ring[0],center)
        for b,c in zip(ring[1:],ring[2:]):
            ans+=abs(det([a,diff(b,center),diff(c,center)]))/6
    return ans


def mixed_poly_volume(configs):
    n=len(configs)
    P=tuple(pts(C,n) for C in configs)
    if n==0:
        return Q(1)
    if all(len(C)<=2 for C in P):
        return abs(det([diff(C[-1],C[0]) for C in P]))/factorial(n)
    if n>3:
        raise ValueError("full polytope factor needs dimension <=3; use a segment witness")
    total=Q(0)
    for signs in product((0,1),repeat=n):
        joint={(Q(0),)*n}
        for k,b in enumerate(signs):
            if b:
                joint={sum_vec(p,q) for p in joint for q in P[k]}
        total+=(-1)**(n-sum(signs))*volume_points(joint,n)
    return total/factorial(n)


def affine_factor(normals,k):
    if k<0:
        raise ValueError("negative tangent dimension")
    m=len(normals)
    return Q(factorial(m)*factorial(k),factorial(m+k))*mixed_poly_volume(normals)


def normal_segment_witness(normals,k):
    if k<0:
        raise ValueError("negative tangent dimension")
    m=len(normals)
    P=tuple(pts(C,m) for C in normals)
    for ends in product(*(range(1,len(C)) for C in P)):
        Vs=[diff(C[j],C[0]) for C,j in zip(P,ends)]
        D=abs(det(Vs))
        if D:
            return dict(segments=tuple((C[0],C[j]) for C,j in zip(P,ends)),
                        determinant=D, lower=Q(factorial(k),factorial(m+k))*D)
    return None

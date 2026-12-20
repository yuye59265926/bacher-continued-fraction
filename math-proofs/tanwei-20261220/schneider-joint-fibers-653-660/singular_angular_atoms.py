"""A181: exact planar zonotope-intersection mixed MA atoms.

A discrete angle entry (u,w) represents (w/4)*abs(det(x-c,u)).
u may be rational, not unit; the supplied length is retained. This is
finite exact arithmetic, not an approximation/error claim for measures.
radial_support_kind uses the geometric radial-affinity promise, not data
from an arbitrary support function. Standard library only.
"""
from fractions import Fraction as Q


def vec(v,n=2):
    v=tuple(map(Q,v))
    if len(v)!=n:
        raise ValueError("vector dimension")
    return v


def cross(a,b):
    return a[0]*b[1]-a[1]*b[0]


def dot(a,b):
    return sum((x*y for x,y in zip(a,b)),Q(0))


def plus(a,b):
    return tuple(x+y for x,y in zip(a,b))


def minus(a,b):
    return tuple(x-y for x,y in zip(a,b))


def scale(x,a):
    return tuple(x*y for y in a)


def entries(angles):
    P=tuple((vec(u),Q(w)) for u,w in angles)
    if any(not any(u) or w<0 for u,w in P):
        raise ValueError("nonzero direction and nonnegative weight required")
    return P


def line_intersection(c,u,d,v):
    z=cross(u,v)
    if not z:
        return None
    return plus(c,scale(cross(minus(d,c),v)/z,u))


def zonotope_mixed_atoms(center1,angles1,center2,angles2):
    p,q=vec(center1),vec(center2)
    A,B=entries(angles1),entries(angles2)
    mass={}
    for u,a in A:
        for v,b in B:
            j=cross(u,v)
            if j and a and b:
                w=line_intersection(p,u,q,v)
                mass[w]=mass.get(w,Q(0))+a*b*abs(j)/8
    return dict(sorted(mass.items()))


def zonotope_subgradient(center,angles,point):
    c,x=vec(center),vec(point)
    z=minus(x,c)
    A={(Q(0),Q(0))}
    for u,w in entries(angles):
        n=(u[1],-u[0])
        h=dot(n,z)
        K=([-1,1] if not h else [1 if h>0 else -1])
        A={plus(p,scale(k*w/4,n)) for p in A for k in K}
    return tuple(sorted(A))


def radial_support_kind(centers):
    """Exactly m poles in R^m of full-dimensional bodies having ray affinity.
    Returns the type of support of their normalized angular mixed measure.
    The ray-affinity condition is a mathematical input, not inferred here.
    """
    m=len(centers)
    if not m:
        raise ValueError("need m>=1 poles")
    C=tuple(vec(c,m) for c in centers)
    if len(set(C))==1:
        return dict(mode="singleton",point=C[0])
    return dict(mode="full_space",point=None)

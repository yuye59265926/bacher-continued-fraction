"""A410: exact rational CAT(0) ball-expansion screening (#887).

All parameters called q are SQUARED dilation factors.  Positive rational
arms and symmetric SQUARED distance caps suffice.  Standard library only.
No optimization package, embedding computation, or claim of a full
arbitrary-radii decision algorithm.
"""
from fractions import Fraction as F
from collections import Counter

def _arms(arms):
    a = tuple(map(F, arms))
    if not a or min(a) <= 0:
        raise ValueError("at least one strictly positive radius required")
    return a

def star_caps(arms):
    a = _arms(arms)
    return tuple(tuple((s+t)**2 if i != j else F(0)
                       for j,t in enumerate(a)) for i,s in enumerate(a))

def _data(arms, caps):
    a = _arms(arms)
    if caps is None:
        return a, star_caps(a)
    C = tuple(tuple(map(F, row)) for row in caps)
    n = len(a)
    if len(C) != n or any(len(row) != n for row in C):
        raise ValueError("square cap array expected")
    if any(C[i][i] != 0 or any(C[i][j] < 0 or C[i][j] != C[j][i]
                              for j in range(n)) for i in range(n)):
        raise ValueError("caps must be symmetric, nonnegative, zero on diagonal")
    return a,C

def _components(a,C,q):
    n = len(a)
    unseen = set(range(n)); cs = []
    while unseen:
        i = min(unseen); unseen.remove(i)
        block = [i]
        for i in block:
            neigh = sorted(j for j in unseen if C[i][j] > q*(a[i]**2 + a[j]**2))
            block.extend(neigh); unseen.difference_update(neigh)
        cs.append(tuple(sorted(block)))
    return tuple(cs)

def strict_components(arms,q,caps_sq=None):
    """An edge requires strict C_ij > q(a_i^2+a_j^2); ties do not join."""
    a,C = _data(arms,caps_sq); q = F(q)
    if q < 0:
        raise ValueError("negative q")
    return _components(a,C,q)

def _clip(a,C,bl):
    outside = [j for j in range(len(a)) if j not in bl]
    return min((max(C[i][j]/a[i]**2 for i in bl) for j in outside), default=None)

def block_clips(arms,q,caps_sq=None):
    """Return (block, external bound or None) without an internal bound."""
    a,C = _data(arms,caps_sq); q = F(q)
    if q < 0:
        raise ValueError("negative q")
    return tuple((b,_clip(a,C,b)) for b in _components(a,C,q))

def _rad(m,a,n,b):
    a,b = F(a),F(b)
    if not isinstance(m,int) or not isinstance(n,int) or min(m,n)<1 or min(a,b)<=0:
        raise ValueError("positive integral counts and positive arms required")
    U,V = 2*(1-F(1,m)),2*(1-F(1,n))
    return a,b,U,V,(a+b)**2

def _root_sum_ge(X,Y,Z):
    if X<0 or Y<0:
        return False
    W = Z-X-Y
    return W <= 0 or 4*X*Y >= W*W

def two_class_feasible(m,a,n,b,q):
    """Whether the universal sharp squared expansion is at most rational q."""
    a,b,U,V,D = _rad(m,a,n,b); q = F(q)
    Z = D-U*a*a-V*b*b
    if Z<0:
        return q >= max(min(U,D/(a*a)),min(V,D/(b*b)))
    return _root_sum_ge((q-U)*a*a,(q-V)*b*b,Z)

def two_class_bracket(m,a,n,b,steps=48):
    """Dyadic enclosure, exact for a clipped branch or single-constraint plateau."""
    a,b,U,V,D = _rad(m,a,n,b)
    Z = D-U*a*a-V*b*b
    if Z<0:
        q=max(min(U,D/(a*a)),min(V,D/(b*b)))
        return q,q
    lo,hi=max(U,V),F(2)
    if two_class_feasible(m,a,n,b,lo):
        return lo,lo
    assert two_class_feasible(m,a,n,b,hi)
    for _ in range(steps):
        z=(lo+hi)/2
        if two_class_feasible(m,a,n,b,z):
            hi=z
        else:
            lo=z
    return lo,hi

def star_upper_certificate(arms,q):
    """(certified, rows): clip, 1/2-length exact internal test, or cardinal cap.
    A False result means unknown, NOT the existence of an obstructing target.
    """
    a=_arms(arms); q=F(q)
    rows=[]
    for b,clip in block_clips(a,q):
        count=Counter(a[i] for i in b)
        bound=2*(1-F(1,len(b)))
        if clip is not None and clip <= q:
            reason="external-clip"
        elif len(count)==2:
            (r,m),(s,n)=sorted(count.items())
            reason="two-length" if two_class_feasible(m,r,n,s,q) else None
        elif bound<=q:
            reason="single-length" if len(count)==1 else "cardinality"
        else:
            reason=None
        rows.append((b,clip,reason))
    return all(row[-1] is not None for row in rows),tuple(rows)

def star_lower_witnesses(arms):
    """Per equal-length group: (indices, simplex squared radius, certified q).
    All other leaves land at the simplex origin. Valid for any arm list.
    """
    a=_arms(arms)
    groups={}
    for i,s in enumerate(a):
        groups.setdefault(s,[]).append(i)
    rows=[]
    for s,I in sorted(groups.items()):
        U=2*(1-F(1,len(I)))
        outside=[t for t in groups if t!=s]
        r2=U*s*s
        if outside:
            r2=min(r2,(s+min(outside))**2)
        rows.append((tuple(I),r2,r2/(s*s)))
    return tuple(rows)

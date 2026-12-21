"""A328: exact triangular Bernstein signs and axis-graded dyadic covers.
Input polynomial: {(x_exponent,y_exponent): int/Fraction}. Stdlib only.
Covers [0,1]^2. No certificate for failure/max-depth, no complexity promise
for arbitrary input. For the unit simplex clip a square certificate with
clip_unit_simplex. Floats are rejected. See #805 for proven sharp class.
"""
from bisect import bisect_left, bisect_right
from collections import defaultdict
from dataclasses import dataclass
from fractions import Fraction as F
from functools import lru_cache
from math import factorial, lcm


def rational(x):
    if not isinstance(x, (int, F)):
        raise TypeError("use int/Fraction, not floating point")
    return F(x)


def prepare(poly, degree=None):
    out = {}
    for (i, j), c in poly.items():
        if type(i) is not int or type(j) is not int or min(i, j) < 0:
            raise ValueError("invalid monomial")
        c = rational(c)
        if c:
            out[i, j] = c
    d = max((i+j for i, j in out), default=0)
    if degree is None:
        degree = d
    if type(degree) is not int or degree < d:
        raise ValueError("degree below polynomial degree")
    return out, degree


@lru_cache(maxsize=None)
def indices(d):
    return tuple((i, j, d-i-j) for i in range(d+1) for j in range(d-i+1))


@lru_cache(maxsize=None)
def multinomial(a):
    den = 1
    for i in a:
        den *= factorial(i)
    return factorial(sum(a))//den


def _linear_times(poly, v):
    out = defaultdict(int)
    for (i, j, k), c in poly.items():
        if v[0]:
            out[i+1, j, k] += c*v[0]
        if v[1]:
            out[i, j+1, k] += c*v[1]
        if v[2]:
            out[i, j, k+1] += c*v[2]
    return out


def _homogeneous(poly, degree, T):
    if len(T) != 3 or any(len(v) != 2 for v in T):
        raise ValueError("three ordered plane vertices required")
    T = tuple(tuple(map(rational, v)) for v in T)
    if not twice_area(T):
        raise ValueError("degenerate triangle")
    q = lcm(*(z.denominator for v in T for z in v))
    X, Y = tuple(tuple(int(q*v[i]) for v in T) for i in (0,1))
    den = lcm(*(c.denominator for c in poly.values()))
    base = {(0,0,0): 1}
    cache = {(0,0,0): base}
    def powers(i, j, k):
        key = (i, j, k)
        if key not in cache:
            if k:
                val = _linear_times(powers(i,j,k-1), (1,1,1))
            elif j:
                val = _linear_times(powers(i,j-1,k), Y)
            else:
                val = _linear_times(powers(i-1,j,k), X)
            cache[key] = val
        return cache[key]
    out = defaultdict(int)
    for (i,j), c in poly.items():
        w = int(den*c) * q**(degree-i-j)
        for a, s in powers(i,j,degree-i-j).items():
            out[a] += w*s
    return out, den*q**degree


def bernstein(poly, triangle, degree=None):
    """Exact dict indexed by ordered barycentric exponent triples."""
    p, d = prepare(poly, degree)
    out, den = _homogeneous(p, d, triangle)
    return {a:F(out[a], den*multinomial(a)) for a in indices(d)}


def twice_area(T):
    (a,b),(x,y),(z,w) = T
    return (x-a)*(w-b)-(y-b)*(z-a)


def slope_family(r, A=1, B=-2, C=2):
    """Only constructs polynomial; caller establishes parameter assumptions."""
    if type(r) is not int or r < 1:
        raise ValueError("positive integer r required")
    return {(2,0):rational(A), (1,r):rational(B), (0,2*r):rational(C)}


def boundary_probe(poly, degree, r, low, high, off, cap=None):
    """Lower left boundary witness, optionally homothetically clipped.
    Returns (sorted-low/upper/off triangle, chosen index, exact coefficient).
    Assumes input low<high, off=(positive_x, nonnegative_y).
    """
    a, b = rational(low), rational(high)
    X, Y = map(rational, off)
    if not (0 <= a < b and X > 0 and Y >= 0 and 1 <= r <= degree-1):
        raise ValueError("invalid boundary probe")
    if cap is not None:
        cap = rational(cap)
        if cap <= 0:
            raise ValueError("positive clip required")
        t = min(F(1), cap/(b-a))
    else:
        t = F(1)
    T = ((F(0),a),(F(0),a+t*(b-a)),(t*X,a+t*(Y-a)))
    idx = (degree-r-1,r,1)
    return T, idx, bernstein(poly,T,degree)[idx]


def rectangle(cell, grade):
    """(x0,x1,y0,y1) from (depth, column, row), widths (2^-grade*d,2^-d)."""
    d,i,j = cell
    return (F(i,1<<(grade*d)),F(i+1,1<<(grade*d)),
            F(j,1<<d),F(j+1,1<<d))


def diagonal_triangles(rect):
    x,z,y,w = rect
    return (((x,y),(z,y),(z,w)), ((x,y),(z,w),(x,w)))


def children(cell, grade):
    d,i,j = cell
    gx = 1<<grade
    return tuple((d+1,gx*i+s,2*j+t) for s in range(gx) for t in (0,1))


@dataclass(frozen=True)
class GradedCover:
    grade: int
    degree: int
    leaves: tuple
    internal: tuple


def build_cover(poly, eps, grade=1, degree=None, max_depth=30):
    """Split bad cells until the two diagonal triangles pass f+eps.
    Raises RuntimeError at max_depth; no negative answer to nonnegativity.
    """
    if type(grade) is not int or grade < 1 or max_depth < 0:
        raise ValueError("bad grade or depth limit")
    p,d = prepare(poly, degree)
    eps = rational(eps)
    if eps < 0:
        raise ValueError("eps must be nonnegative")
    p[0,0] = p.get((0,0),F(0))+eps
    good,bad = [],[]
    todo = [(0,0,0)]
    while todo:
        cell = todo.pop()
        for T in diagonal_triangles(rectangle(cell,grade)):
            nums,_ = _homogeneous(p,d,T)
            if any(v < 0 for v in nums.values()):
                if cell[0] == max_depth:
                    raise RuntimeError("depth cap; no certificate from this run")
                bad.append(cell)
                todo.extend(reversed(children(cell,grade)))
                break
        else:
            good.append(cell)
    return GradedCover(grade,d,tuple(good),tuple(bad))


def balance_quadtree(cover):
    """One-cell Chebyshev halo of internal squares, with no deeper splits."""
    if cover.grade != 1:
        raise ValueError("angle balance is asserted only for squares")
    inner = set()
    for d,i,j in cover.internal:
        m = 1<<d
        inner.update((d,x,y) for x in range(max(i-1,0),min(i+2,m))
                     for y in range(max(j-1,0),min(j+2,m)))
    pending = [(0,0,0)]
    leaves = []
    found = set()
    while pending:
        cell = pending.pop()
        if cell in inner:
            found.add(cell)
            pending.extend(reversed(children(cell,1)))
        else:
            leaves.append(cell)
    if found != inner:
        raise ValueError("input not an ancestor-closed quadtree cover")
    return GradedCover(1,cover.degree,tuple(leaves),tuple(sorted(inner)))


def conforming_triangles(cover):
    """Refines each passing diagonal triangulation; no numerical geometry.
    To guarantee angles >= pi/4 for grade=1 call balance_quadtree first.
    For grade>1 the fan is conforming but no uniform angle is claimed.
    """
    rects = [rectangle(cell,cover.grade) for cell in cover.leaves]
    H,V = defaultdict(set),defaultdict(set)
    for x,z,y,w in rects:
        for X in (x,z):
            for Y in (y,w):
                H[Y].add(X)
                V[X].add(Y)
    H = {k:sorted(v) for k,v in H.items()}
    V = {k:sorted(v) for k,v in V.items()}
    def window(seq,a,b):
        return seq[bisect_left(seq,a):bisect_right(seq,b)]
    for x,z,y,w in rects:
        border = ([(a,y) for a in window(H[y],x,z)[:-1]]
                  + [(z,b) for b in window(V[z],y,w)[:-1]]
                  + [(a,w) for a in window(H[w],x,z)[:0:-1]]
                  + [(x,b) for b in window(V[x],y,w)[:0:-1]])
        ctr = ((x+z)/2,(y+w)/2)
        for i,v in enumerate(border):
            yield (ctr,v,border[(i+1)%len(border)])


def clip_unit_simplex(triangles):
    """Restrict a conforming triangular certificate in [0,1]^2 to x+y<=1."""
    for T in triangles:
        U = []
        for i,u in enumerate(T):
            v = T[(i+1)%3]
            a,b = sum(u)-1,sum(v)-1
            if a <= 0:
                U.append(u)
            if min(a,b) < 0 < max(a,b):
                t = F(a)/F(a-b)
                U.append(tuple((1-t)*x+t*y for x,y in zip(u,v)))
        for i in range(1,len(U)-1):
            W = (U[0],U[i],U[i+1])
            if twice_area(W):
                yield W


if __name__ == "__main__":
    for g in (1,2):
        raw = build_cover(slope_family(2),F(1,2**16),grade=g)
        out = balance_quadtree(raw) if g==1 else raw
        print("grade",g,"raw cells",len(raw.leaves),
              "conforming triangles",sum(1 for _ in conforming_triangles(out)))

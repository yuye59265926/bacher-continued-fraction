"""A161: exact affine-germ recovery for rational convex polynomial data.

Polynomials are {exponent_tuple: coefficient}; bases are lists of row
vectors. Convexity near the point (or on one flat half-neighborhood)
is a PROMISE, not tested. No dependencies outside the Python stdlib.
"""
from fractions import Fraction as Q
from itertools import combinations
from math import comb


def clean(polynomial):
    return {tuple(a): Q(c) for a, c in polynomial.items() if c}


def add(*polynomials):
    ans = {}
    for polynomial in polynomials:
        for a, c in polynomial.items():
            ans[a] = ans.get(a, 0) + c
    return clean(ans)


def scale(polynomial, factor):
    return clean({a: factor*c for a, c in polynomial.items()})


def mul(p, q):
    ans = {}
    for a, c in p.items():
        for b, d in q.items():
            e = tuple(i+j for i, j in zip(a,b))
            ans[e] = ans.get(e, 0) + c*d
    return clean(ans)


def power(p, exponent, n):
    out = {(0,)*n: Q(1)}
    for _ in range(exponent):
        out = mul(out,p)
    return out


def translate(p, point):
    """Return p(point+x); exact and sparse, exponential in worst case."""
    n = len(point)
    point = tuple(map(Q,point))
    out = {}
    for a,c in p.items():
        if len(a) != n or any(not isinstance(k,int) or k < 0 for k in a):
            raise ValueError("invalid exponent tuple")
        term = {(0,)*n: Q(c)}
        for i, k in enumerate(a):
            factor = {tuple(j if z == i else 0 for z in range(n)):
                      comb(k,j)*point[i]**(k-j) for j in range(k+1)}
            term = mul(term,clean(factor))
        out = add(out,term)
    return out


def restrict(p,basis):
    """Pull back p along x=sum_j a_j*basis[j]."""
    k = len(basis)
    if not k:
        return clean({(): Q(p.get((0,)*len(next(iter(p),())),0))})
    out = {}
    for a,c in p.items():
        term = {(0,)*k: Q(c)}
        for i,e in enumerate(a):
            if e:
                lin = clean({tuple(int(l == j) for l in range(k)): basis[j][i]
                             for j in range(k)})
                term = mul(term, power(lin,e,k))
        out = add(out,term)
    return out


def _rref(rows,n):
    mat = [list(map(Q,row)) for row in rows]
    if any(len(row) != n for row in mat):
        raise ValueError("row width")
    pivots = []
    for j in range(n):
        r = len(pivots)
        loc = next((i for i in range(r,len(mat)) if mat[i][j]),None)
        if loc is None:
            continue
        mat[r],mat[loc] = mat[loc],mat[r]
        u = mat[r][j]
        mat[r] = [v/u for v in mat[r]]
        for k in range(len(mat)):
            if k != r and mat[k][j]:
                u = mat[k][j]
                mat[k] = [a-u*b for a,b in zip(mat[k],mat[r])]
        pivots.append(j)
    return mat,pivots


def rank(rows,n):
    return len(_rref(rows,n)[1])


def kernel(rows,n):
    mat,pivots = _rref(rows,n)
    out=[]
    for j in range(n):
        if j not in pivots:
            v=[Q(0)]*n
            v[j]=Q(1)
            for i,p in enumerate(pivots):
                v[p]=-mat[i][j]
            out.append(tuple(v))
    return out


def _combine(coeff,basis):
    return tuple(sum(c*v[j] for c,v in zip(coeff,basis))
                 for j in range(len(basis[0])))


def directional_rows(part,k):
    """Coefficient rows of the operator u -> partial_u(part)."""
    rows={}
    for a,c in part.items():
        for j,e in enumerate(a):
            if e:
                b = a[:j] + (e-1,) + a[j+1:]
                rows.setdefault(b,[Q(0)]*k)[j] += c*e
    return list(rows.values())


def contact_flat(polynomial,point):
    """Return (basis of all formal affine line directions, reduction steps).

    This returns exactly the real direction set under its convexity
    promise. Each step is (degree, old_dimension, new_dimension).
    A tangentially nonconvex extension outside a curved phase is not
    a valid input just because the original glued function is convex.
    """
    n=len(point)
    basis=kernel([],n)
    series={a:c for a,c in translate(polynomial,point).items() if sum(a)>=2}
    steps=[]
    while basis:
        reduced=restrict(series,basis)
        if not reduced:
            break
        m=min(map(sum,reduced))
        part={a:c for a,c in reduced.items() if sum(a)==m}
        k=len(basis)
        ker=kernel(directional_rows(part,k),k)
        steps.append((m,k,len(ker)))
        basis=[_combine(vec,basis) for vec in ker]
    return basis,steps


def seam_common_flat(minus,plus,point,normal,jump):
    """Common branch-affinity directions; tangent constraint if jump is true.

    Under the promise, this gives the true two-sided flat at a flat seam,
    and a certified subspace of it at a curved seam with convex extensions.
    Caller supplies seam normal and a correct jump flag.
    """
    n=len(point)
    if len(normal)!=n or not any(normal):
        raise ValueError("nonzero seam normal")
    a=contact_flat(minus,point)[0]
    b=contact_flat(plus,point)[0]
    return kernel(kernel(a,n)+kernel(b,n)+([normal] if jump else []),n)


def hall_for_flats(flats,n):
    """Test Hall on orthogonal complements; restricted input must be linear."""
    normals=[kernel(basis,n) for basis in flats]
    for size in range(1,len(normals)+1):
        for ids in combinations(range(len(normals)),size):
            r=rank([v for i in ids for v in normals[i]],n)
            if r < size:
                return False,ids,r
    return True,None,None


if __name__=="__main__":
    f={(2,0,0):1,(0,4,0):1,(0,0,6):1}
    assert contact_flat(f,(0,0,0)) == ([],[(2,3,2),(4,2,1),(6,1,0)])
    print("A161 minimal example OK")

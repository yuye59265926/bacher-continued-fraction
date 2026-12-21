"""A434: exact block-radius tests and rational CAT(0) midpoint-chain certificates.

All matrices store SQUARED distances. Block diagonals are zero; r2 is a
list of squared half internal lengths (0 denotes a singleton block).
The generic chain verifier accepts arbitrary finite labelled distances.
A failed search is not a positive recognition test. Python stdlib only.
"""
from fractions import Fraction as F
from itertools import combinations
from math import isqrt


def _matrix(D):
    A = tuple(tuple(map(F, row)) for row in D)
    n = len(A)
    if any(len(row) != n for row in A):
        raise ValueError("square table required")
    if any(A[i][i] for i in range(n)) or any(
            A[i][j] != A[j][i] or A[i][j] <= 0 for i, j in combinations(range(n), 2)):
        raise ValueError("zero diagonal, symmetric positive off-diagonal required")
    return A


def _blocks(r2, C):
    R, A = tuple(map(F, r2)), _matrix(C)
    if len(R) != len(A) or any(r < 0 for r in R):
        raise ValueError("one nonnegative squared half internal length per block")
    return R, A


def _sum_le(X, Y, Z):
    """Exact sqrt(X) <= sqrt(Y)+sqrt(Z), X,Y,Z nonnegative."""
    e = X-Y-Z
    return e <= 0 or e*e <= 4*Y*Z


def sqrt_bounds(X, bits=48):
    X = F(X)
    if X < 0 or bits < 0:
        raise ValueError("nonnegative radicand and precision required")
    s = 1 << bits
    q = F(isqrt((X.numerator*s*s)//X.denominator), s)
    return q, q if q*q == X else q+F(1, s)


def _components(R, C):
    todo = set(range(len(R)))
    out = []
    while todo:
        first = min(todo)
        todo.remove(first)
        block = [first]
        for i in block:
            discover = sorted(j for j in todo if C[i][j] == R[i]+R[j])
            todo.difference_update(discover)
            block.extend(discover)
        out.append(tuple(sorted(block)))
    return tuple(out)


def saturated_outlier(r2, C, outlier):
    """Exact decision when all non-outliers are connected by saturation.

    YES records a feasible squared auxiliary radius and its maximum. NO
    certifies genuine nonembeddability; UNKNOWN records lack of coverage.
    Positive r2 means any block size at least 2 with this constant radius.
    """
    R, A = _blocks(r2, C)
    n = len(R)
    if not 0 <= outlier < n or n < 2:
        raise ValueError("outlier plus a nonempty anchor set required")
    I = tuple(i for i in range(n) if i != outlier)
    for i, j in combinations(range(n), 2):
        if A[i][j] < R[i]+R[j]:
            return {"status":"no", "pair":(i,j), "kind":"two-midpoint lower"}
    if len(_components(tuple(R[i] for i in I),
                       tuple(tuple(A[i][j] for j in I) for i in I))) > 1:
        return {"status":"unknown", "kind":"anchor saturation disconnected"}
    for i, j in combinations(I, 2):
        if not _sum_le(A[i][j], R[i], R[j]):
            return {"status":"no", "pair":(i,j), "kind":"common-center upper"}
    j = min(I, key=lambda i: A[i][outlier]-R[i])
    U = A[j][outlier]-R[j]
    for i in I:
        if not _sum_le(A[i][outlier], R[i], U):
            return {"status":"no", "pair":(i,j), "U2":U, "kind":"outlier height gap"}
    return {"status":"yes", "kind":"saturated outlier exact", "H2":U,
            "inflated2":tuple(U if i == outlier else R[i] for i in range(n)),
            "max_height_anchor":j}


def inflated_axis_check(r2, C, h2):
    """Check supplied positive construction (axes followed by twin thinning)."""
    R, A = _blocks(r2, C)
    H = tuple(map(F, h2))
    if len(H) != len(R) or any(h < r for h, r in zip(H, R)):
        raise ValueError("one supplied squared height >= target radius squared per group")
    return all(H[i]+H[j] <= A[i][j] and _sum_le(A[i][j], H[i], H[j])
               for i,j in combinations(range(len(R)), 2))


def axis_layers(radii, C):
    """Optional exact threshold layer recipe when chosen heights are rational.

    Returns (weight, allowed-coordinate-pairs) layers. Within each group,
    distinct labels never share an allowed coordinate edge. The origin
    handles zero-radius singleton labels; no division by zero.
    """
    h = tuple(map(F, radii))
    if any(v < 0 for v in h):
        raise ValueError("nonnegative rational heights required")
    H, A = _blocks(tuple(v*v for v in h), C)
    if not inflated_axis_check(H, A, H):
        raise ValueError("not a valid axis template for supplied heights")
    marks = {(i,j):(A[i][j]-H[i]-H[j])/(2*h[i]*h[j])
             for i,j in combinations(range(len(h)), 2) if h[i]*h[j]}
    t = sorted({F(0), F(1), *marks.values()})
    return tuple((b-a, tuple(k for k, v in marks.items() if v <= a))
                 for a,b in zip(t, t[1:]))


def _anchor_gap(R, A, k, path, bits):
    n = len(R)
    p = tuple(path)
    if not p or not 0 <= k < n or any(i == k or not 0 <= i < n for i in p):
        raise ValueError("nonempty path of distinct-from-outlier anchor indices required")
    i, j = p[0], p[-1]
    L = max(sqrt_bounds(R[k],bits)[0],
            sqrt_bounds(A[i][k],bits)[0]-sqrt_bounds(R[i],bits)[1])
    U = sqrt_bounds(A[j][k]-R[j],bits)[1]
    return L-U-sum(sqrt_bounds(A[a][b]-R[a]-R[b],bits)[1]
                   for a,b in zip(p,p[1:]) if a != b)


def anchor_path_gap(r2, C, k, path, bits=48):
    """Strict positive output certifies impossibility, not just a failed model."""
    R, A = _blocks(r2,C)
    return _anchor_gap(R,A,k,path,bits)


def search_anchor(r2, C, bits=48):
    R,A = _blocks(r2,C)
    n = len(R)
    for i,j in combinations(range(n),2):
        if A[i][j] < R[i]+R[j]:
            return {"status":"no", "pair":(i,j), "kind":"two-midpoint lower"}
    E = [[F(0) if i == j else sqrt_bounds(A[i][j]-R[i]-R[j],bits)[1]
          for j in range(n)] for i in range(n)]
    for out in range(n):
        I = tuple(i for i in range(n) if i != out)
        W = [row[:] for row in E]
        P = [[(i,) if i == j else (i,j) for j in range(n)] for i in range(n)]
        for z in I:
            for i in I:
                for j in I:
                    if W[i][z]+W[z][j] < W[i][j]:
                        W[i][j] = W[i][z]+W[z][j]
                        P[i][j] = P[i][z][:-1]+P[z][j]
        for i in I:
            for j in I:
                gap = _anchor_gap(R,A,out,P[i][j],bits)
                if gap > 0:
                    return {"status":"no","kind":"anchor path","gap":gap,
                            "outlier":out,"path":P[i][j],"bits":bits}
    return {"status":"unknown","kind":"no positive certified gap"}


def _radicand(D, p, q, rho):
    a,b = p
    c,d = q
    return (rho*(D[a][c]+D[a][d]+D[b][c]+D[b][d])-D[a][b]-D[c][d])/4


def midpoint_chain(D, y, z, path, rho=1, bits=48):
    """Check a midpoint path; excludes squared distortion <=rho if status=no.

    Each path item (a,b) stands for a true midpoint. A repeated index in a
    pair stands for a labelled singleton. Positive gap is rigorously lower
    bounded from rational input. Other statuses are inconclusive.
    """
    A, rho = _matrix(D), F(rho)
    n = len(A)
    if rho < 1 or y == z:
        raise ValueError("rho >= 1 and distinct endpoints required")
    P = ((y,y),)+tuple(tuple(p) for p in path)+((z,z),)
    if any(len(p) != 2 or any(not 0 <= a < n for a in p) for p in P):
        raise ValueError("invalid indices")
    U = F(0)
    for p,q in zip(P,P[1:]):
        if set(p) == set(q):
            continue
        g = _radicand(A,p,q,rho)
        if g < 0:
            return {"status":"no","kind":"negative radicand","edge":(p,q),"radicand":g}
        U += sqrt_bounds(g,bits)[1]
    gap = sqrt_bounds(A[y][z],bits)[0]-U
    return {"status":"no" if gap>0 else "unknown", "kind":"midpoint path", "gap":gap}


def search_midpoint_chain(D, y, z, candidates=None, rho=1, bits=48):
    """Shortest path on supplied midpoints (all O(n^2) pairs by default)."""
    A,rho = _matrix(D),F(rho)
    n = len(A)
    if not (0 <= y < n and 0 <= z < n and y != z and rho >= 1):
        raise ValueError("invalid endpoints or rho")
    M = tuple(combinations(range(n),2)) if candidates is None else tuple(
        sorted({tuple(sorted(p)) for p in candidates if len(p)==2 and p[0]!=p[1]}))
    P = ((y,y),(z,z))+M
    if any(not 0 <= a < n for p in P for a in p):
        raise ValueError("invalid candidate indices")
    m = len(P)
    W = [[F(0)]*m for _ in range(m)]
    for i,j in combinations(range(m),2):
        g = _radicand(A,P[i],P[j],rho)
        if g<0:
            return {"status":"no","kind":"negative radicand","edge":(P[i],P[j]),"radicand":g}
        W[i][j] = W[j][i] = sqrt_bounds(g,bits)[1]
    dist, prev, seen = [None]*m, [-1]*m, set()
    dist[0] = F(0)
    while 1 not in seen:
        i = min((j for j in range(m) if j not in seen and dist[j] is not None),
                key=lambda j:dist[j])
        seen.add(i)
        for j in range(m):
            val = dist[i]+W[i][j]
            if j not in seen and (dist[j] is None or val < dist[j]):
                dist[j], prev[j] = val, i
    i, tail = prev[1], []
    while i > 0:
        tail.append(P[i])
        i = prev[i]
    path = tuple(reversed(tail))
    out = midpoint_chain(A,y,z,path,rho,bits)
    out.update({"path":path,"endpoints":(y,z),"rho":rho,"bits":bits})
    return out

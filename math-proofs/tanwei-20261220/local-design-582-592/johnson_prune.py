"""Exact moment-kernel and tight-support checks on a finite uniform slice.

Methods concern finite block incidence and nonnegative local Boolean tables.
Only the Python standard library is required. Nothing here infers a design
from sampling noise or searches hidden Markov models.
"""
from fractions import Fraction as Q
from itertools import combinations
from math import comb, isqrt


def c(n, j):
    return comb(n, j) if 0 <= j <= n else 0


def solve(A, b):
    W = [[Q(x) for x in row] + [Q(y)] for row, y in zip(A, b)]
    n = len(W)
    for i in range(n):
        k = next(k for k in range(i, n) if W[k][i])
        W[k], W[i] = W[i], W[k]
        p = W[i][i]
        W[i] = [x / p for x in W[i]]
        for k in range(n):
            if k != i and W[k][i]:
                p = W[k][i]
                W[k] = [x - p*y for x, y in zip(W[k], W[i])]
    return tuple(row[-1] for row in W)


def slice_kernel(m, k, e):
    """Return a rational Johnson kernel, indexed by feasible intersections."""
    if not (e >= 1 and k >= 2*e and m-k >= 2*e+2):
        raise ValueError("require k>=2e and m-k>=2e+2")
    q = [Q(c(k,j), c(m,j)) for j in range(2*e+1)]
    M = []
    for i in range(e+1):
        row = [Q(0)]*(e+1)
        for a in range(e+1):
            for b in range(e-a+1):
                for d in range(e-a-b+1):
                    h = e-a-b-d
                    n = c(i,a)*c(k-i,b)*c(e-i,d)*c(m-k-e+i,h)
                    row[a+b] += n*q[2*e-a-d]
        M.append(row)
    g = solve(M, [i==e for i in range(e+1)])
    return {s:sum(c(s,j)*c(k-s,e-j)*g[j] for j in range(e+1))
            for s in range(max(0,2*k-m), k+1)}


def face_bounds(m, k, e):
    """Return L, lambda_lower, and sufficient D-block exact-snap delta."""
    K = slice_kernel(m,k,e)
    D, d = c(m,e), c(k,e)
    assert K[k] == D
    y = Q(c(m-2*e,k-e), c(m,k))
    L = 2*d*d + Q(d*d,D) + 2*Q(c(k,2*e)*c(k+1,e),c(k,2*e-1))
    gamma = min(abs(z) for s,z in K.items() if s!=k and z)
    return L, y, y/L*gamma/(2*(D+gamma))


def witt_tolerance():
    """Return an absolute cap on eta and a sufficient visible relative delta."""
    L,y,_ = face_bounds(23,7,2)
    eta = Q(1,100000)
    return eta, y/L*eta/(24+eta)


def masks(m, j):
    for S in combinations(range(m),j):
        yield sum(1<<i for i in S)


def witt_sevens():
    """One known Witt design, labelled by the affine orbit modulo 23."""
    seed=(0,1,3,12,15,21,22)
    scales={a*a % 23 for a in range(1,23)}
    return tuple(sorted({sum(1<<((a*i+b)%23) for i in seed)
                         for a in scales for b in range(23)}))


def witt_core(sevens):
    """Geometric check of a 253/254-support candidate; return exact core, extra.

    Blocks are 23-bit masks of size 7 (complements of Boolean 16-local blocks).
    Raises ValueError when no Witt core exists in supplied support.
    """
    S=tuple(sorted(set(sevens)))
    if len(S)!=len(sevens) or len(S) not in (253,254):
        raise ValueError("require 253 or 254 distinct blocks")
    if any(not 0<x<1<<23 or x.bit_count()!=7 for x in S):
        raise ValueError("blocks must be seven-subsets of 23 points")
    first=False
    candidates=set()
    for x,y in combinations(S,2):
        if (x&y).bit_count() not in (1,3):
            if not first:
                first=True
                candidates={x,y}
            else:
                candidates.intersection_update((x,y))
            if not candidates:
                raise ValueError("no core")
    if len(S)==253 and not first:
        return S,None
    if len(S)==254 and len(candidates)==1:
        z,=candidates
        return tuple(x for x in S if x!=z),z
    raise ValueError("no unique core")


def codim_one_mass(values):
    """Compare codimension-one mass using nonzero K scaled by D/24."""
    return sum(Q(v)/(24+v) for v in values)


def close_primes(n, start):
    """Small deterministic test input generator; not needed for moment tool."""
    ans=[]
    for p in range(max(3,start)|1,10**12,2):
        if all(p%d for d in range(3,isqrt(p)+1,2)):
            ans.append(p)
            if len(ans)==n:
                return tuple(ans)
    raise ValueError("interval exhausted")


if __name__=="__main__":
    print("Witt kernel:",slice_kernel(23,7,2))
    print("moment bounds:",face_bounds(23,7,2))
    print("visible tolerance:",witt_tolerance())
    print("one support:",witt_core(witt_sevens())[1] is None)

#!/usr/bin/env python3
"""Exact, direction-free signed radial projection-patch certificates.

Run: python uniform_radial_projection_patch.py --example
     python uniform_radial_projection_patch.py < input.json > certificate.json
     python uniform_radial_projection_patch.py --verify < certificate.json

Input keys: dimension, max_subspaces, moment_order_half, tv_target.
The rational certificate gives a common signed radial numerator M; divide by
B times the ball volume. For each list of at most max_subspaces proper
subspaces, the proof defines a separate directional-derivative correction.
No direction list is used in generating M. Fractions are JSON integers or
"numerator/denominator" strings. This is not a test for arbitrary marginals.
"""
import argparse
from fractions import Fraction as F
import json
from math import factorial, prod
import sys
if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)


def rational(a):
    if type(a) not in (int, str, F):
        raise ValueError("exact rationals only")
    return F(a)


def params(d, j, m, eta):
    # Engineering limits, not mathematical cutoffs.
    if any(type(a) is not int for a in (d, j, m)):
        raise ValueError("integer dimension, cap and moment order required")
    if not (3 <= d <= 16 and 1 <= j <= 16 and 1 <= m <= 12):
        raise ValueError("supported: dimension 3..16, cap 1..16, half-order 1..12")
    eta = rational(eta)
    if not 0 < eta <= 1:
        raise ValueError("target TV must be in (0,1]")
    k = max(j, m + 1)
    c = F(2**(k-1)*factorial(k), (2*k)**(2*k))
    D = 6*k + 2
    G = (1+d)**(2*k+1)*d**k*prod(range(D-2*k+1,D+1))
    return eta, k, c, G


def integral(lo, hi, p):
    return (hi**p - lo**p)/p


def solve(A, b):
    rows = [list(row) + [v] for row,v in zip(A,b)]
    n = len(rows)
    for j in range(n):
        i = next((i for i in range(j,n) if rows[i][j]),None)
        if i is None:
            raise ValueError("singular annulus moment matrix")
        rows[j],rows[i] = rows[i],rows[j]
        u = rows[j][j]
        rows[j] = [x/u for x in rows[j]]
        for i in range(n):
            if i != j and rows[i][j]:
                u = rows[i][j]
                rows[i] = [x-u*y for x,y in zip(rows[i],rows[j])]
    return [row[-1] for row in rows]


def verify(certificate):
    d = certificate["dimension"]
    j = certificate["max_subspaces"]
    m = certificate["moment_order_half"]
    eta,k,c,G = params(d,j,m,certificate["tv_target"])
    a = rational(certificate["core_negative_height"])
    eps = rational(certificate["core_radius"])
    B = rational(certificate["base_height"])
    if rational(certificate["direction_free_origin_floor"]) != c:
        raise ValueError("wrong uniform origin bound")
    if rational(certificate["derivative_coefficient_bound"]) != G:
        raise ValueError("wrong uniform coefficient bound")
    if certificate["differential_pair_count"] != k or a != c/4:
        raise ValueError("wrong derivative order or core negative height")
    if B < max(2*G,G/eta) or not 0 < eps <= F(1,4) or 2*G*eps**2 > c:
        raise ValueError("base/core positivity bounds fail")
    last = None
    bands = []
    for row in certificate["annuli"]:
        lo,hi,b = [rational(row[x]) for x in ("lo","hi","height")]
        if not F(1,2) <= lo < hi <= F(3,4) or last is not None and last >= lo:
            raise ValueError("annuli must be ordered and disjoint")
        if abs(b) > F(G,2):
            raise ValueError("annular positivity bound fails")
        bands.append((lo,hi,b))
        last = hi
    if len(bands) != m+1:
        raise ValueError("wrong annulus count")
    for t in range(m+1):
        p = d+2*t
        if sum(b*integral(l,u,p) for l,u,b in bands) != (B+a)*eps**p/p:
            raise ValueError("mass/moment balance fails")
    radial = ((B+a)*eps**d+sum(abs(b)*(hi**d-lo**d)
                               for lo,hi,b in bands))/B
    tv = (radial+G/B)/2
    if not radial < eta or not tv < eta:
        raise ValueError("target TV fails")
    return {"ok":True, "tv_upper_bound":str(tv), "moment_order":2*m,
            "max_subspaces":j, "negative_core_radius":str(eps)}


def make(dimension, max_subspaces, moment_order_half, tv_target):
    d,j,m = dimension,max_subspaces,moment_order_half
    eta,k,c,G = params(d,j,m,tv_target)
    B = max(F(2*G),G/eta)
    a = c/4
    bands = [(F(1,2)+F(i,4*(m+1)),F(1,2)+F(2*i+1,8*(m+1)))
             for i in range(m+1)]
    A = [[integral(l,u,d+2*t) for l,u in bands] for t in range(m+1)]
    eps = F(1,4)
    while True:
        if 2*G*eps**2 <= c:
            b = solve(A,[(B+a)*eps**(d+2*t)/(d+2*t) for t in range(m+1)])
            radial = ((B+a)*eps**d+sum(abs(b_i)*(u**d-l**d)
                                       for (l,u),b_i in zip(bands,b)))/B
            if max(map(abs,b)) <= F(G,2) and radial < eta:
                break
        eps /= 2
    result = {"dimension":d,"max_subspaces":j,"moment_order_half":m,
              "tv_target":str(eta),"differential_pair_count":k,
              "direction_free_origin_floor":str(c),
              "derivative_coefficient_bound":str(G),
              "base_height":str(B),"core_negative_height":str(a),
              "core_radius":str(eps),
              "annuli":[{"lo":str(l),"hi":str(u),"height":str(b_i)}
                        for (l,u),b_i in zip(bands,b)]}
    verify(result)
    return result


def multiply(p,q):
    out = {}
    for e,a in p.items():
        for f,b in q.items():
            h = tuple(x+y for x,y in zip(e,f))
            out[h] = out.get(h,0)+a*b
    return {e:v for e,v in out.items() if v}


def directional_derivative(P,w):
    out = {}
    for e,c in P.items():
        for i,n in enumerate(e):
            if n and w[i]:
                f = e[:i]+(n-1,)+e[i+1:]
                out[f] = out.get(f,0)+n*c*w[i]
    return {e:v for e,v in out.items() if v}


def polynomial(d, weights, k, full=True):
    """Inside-ball derivative g, with rational normals normalized in pairs.

    Small-scale inspection only; polynomial term count grows rapidly.
    We repeat the first normal to achieve pair count k.
    """
    if not 1 <= len(weights) <= k or not 1 <= k <= 7 or not 2 <= d <= 6:
        raise ValueError("polynomial inspection supports d=2..6, k=1..7, at most k normals")
    normals = [tuple(rational(a) for a in w) for w in weights]
    if any(len(w) != d or not any(w) for w in normals):
        raise ValueError("invalid normal")
    normals += [normals[0]]*(k-len(normals))
    zero = (0,)*d
    r2 = {zero[:i]+(2,)+zero[i+1:]:F(1) for i in range(d)}
    p = {zero:F(1)}
    for _ in range(k):
        p = multiply(p,r2)
    if full:
        one_minus_r2 = {zero:F(1),**{e:-v for e,v in r2.items()}}
        for _ in range(2*k+1):
            p = multiply(p,one_minus_r2)
    for w in normals:
        n = sum(x*x for x in w)
        p = directional_derivative(directional_derivative(p,w),[x/n for x in w])
    return p


def example():
    return {"dimension":3,"max_subspaces":3,"moment_order_half":2,"tv_target":"1/100"}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--example",action="store_true")
    modes.add_argument("--verify",action="store_true")
    args = parser.parse_args()
    try:
        out = example() if args.example else (
            verify(json.load(sys.stdin)) if args.verify else make(**json.load(sys.stdin)))
        print(json.dumps(out,indent=2))
    except (KeyError,ValueError,ZeroDivisionError,TypeError) as e:
        print(str(e),file=sys.stderr)
        raise SystemExit(2)

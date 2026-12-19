#!/usr/bin/env python3
"""Exact rational lower certificates for finite arcsine correlation-energy graphs.

Input JSON fields: n, order, segments [[u,v,sign,length,tangent_at],...],
potentials [[constant,x_coeff,...],...] (one per vertex), and exactly one of
grid (number of subdivisions of [-1,1]) or sos {constant,squares}.
Each square is [nonnegative_weight,[a0,a1,...,an]].
Fractions are integers or strings. Indices are zero-based. The supplied graph
must already be the cut graph, with twists assigned on the last segment.
This verifies a lower bound, not a solver or a convergence-rate estimator.
"""
import json
import sys
from fractions import Fraction as F
from itertools import product
from math import comb


def rat(x):
    if type(x) not in (str, int, F):
        raise ValueError("expected an exact rational (integer or string)")
    return F(x)


def taylor_tangent(order, u):
    if type(order) is not int or order < 1:
        raise ValueError("positive integer order required")
    u = rat(u)
    if not -1 <= u <= 1:
        raise ValueError("tangent point outside [-1,1]")
    total, slope = F(0), F(0)
    for k in range(1,order+1):
        c = F(2**(k+1), k*k*comb(2*k,k))
        total += c*(1-u)**k
        slope -= k*c*(1-u)**(k-1)
    return total-slope*u, slope


def moment(k):
    return F(0) if k%2 else F(comb(k,k//2),2**k)


def poly(c, x):
    v=F(0)
    for a in reversed(c):
        v=v*x+a
    return v


def verify(spec):
    n=spec["n"]
    if type(n) is not int or n < 1:
        raise ValueError("positive integer n required")
    order=spec["order"]
    taylor_tangent(order,0)
    potentials=[tuple(map(rat,c)) for c in spec["potentials"]]
    if len(potentials)!=n:
        raise ValueError("one polynomial per vertex required")
    cross={}
    baseline=F(0)
    for u,v,s,ell,z0 in spec["segments"]:
        if type(u) is not int or type(v) is not int or not 0<=u<n or not 0<=v<n or u==v:
            raise ValueError("edges must have distinct valid endpoints")
        if type(s) is not int or s not in (-1,1) or rat(ell)<=0:
            raise ValueError("invalid sign or segment length")
        a,b=taylor_tangent(order,z0)
        ell=rat(ell)
        baseline += a/ell
        key=tuple(sorted((u,v)))
        cross[key]=cross.get(key,F(0))+2*s*b/ell
    if ("grid" in spec)==("sos" in spec):
        raise ValueError("provide exactly one of grid or sos")
    if "grid" in spec:
        m=spec["grid"]
        if type(m) is not int or m<1:
            raise ValueError("grid needs positive integer subdivisions")
        values=[F(-1)+F(2*k,m) for k in range(m+1)]
        table=[[poly(c,v) for v in values] for c in potentials]
        edges=[(u,v,a) for (u,v),a in cross.items() if a]
        mintick=min(sum(a*values[i[u]]*values[i[v]] for u,v,a in edges)-
                    sum(table[u][i[u]] for u in range(n))
                    for i in product(range(m+1),repeat=n))
        lip=2*sum(map(abs,cross.values()))+sum(k*abs(a) for p in potentials for k,a in enumerate(p) if k)
        b0=mintick-F(lip)/m
        method="grid"
    else:
        cert=spec["sos"]
        b0=rat(cert["constant"])
        coeff={}
        def add(key,val):
            coeff[key]=coeff.get(key,F(0))+val
        add((),-b0)
        for key,val in cross.items():
            add(key,val)
        for i,p in enumerate(potentials):
            for k,val in enumerate(p):
                add((i,)*k,-val)
        for w,a in cert["squares"]:
            w=rat(w)
            a=tuple(map(rat,a))
            if w<0 or len(a)!=n+1:
                raise ValueError("invalid affine square")
            for i in range(n+1):
                for j in range(i,n+1):
                    key=tuple(q-1 for q in (i,j) if q)
                    add(key,-w*a[i]*a[j]*(1 if i==j else 2))
        if any(coeff.values()):
            raise ValueError("SOS identity does not match exactly")
        method="sos"
    integ=sum(a*moment(k) for p in potentials for k,a in enumerate(p))
    bound=(baseline+b0+integ)/16
    return {"lower_bound":str(bound),"nonnegative_lower_bound":str(max(F(0),bound)),
            "pointwise_residual_lower":str(b0),"method":method}


def triangle_example(order=12):
    a,b=taylor_tangent(order,F(1,2))
    return {"n":3,"order":order,
            "segments":[[0,1,-1,1,"1/2"],[1,2,-1,1,"1/2"],[2,0,-1,1,"1/2"]],
            "potentials":[[0,0,str(b)]]*3,
            "sos":{"constant":0,"squares":[[str(-b),[0,1,1,1]]]}}


def main():
    if sys.argv[1:]==["--example"]:
        print(json.dumps(triangle_example(),ensure_ascii=False))
    elif len(sys.argv)==1:
        print(json.dumps(verify(json.load(sys.stdin)),ensure_ascii=False))
    else:
        raise SystemExit("usage: arcsine_energy_certificate.py [--example]")


if __name__=="__main__":
    main()

#!/usr/bin/env python3
"""Fractional-color certificate and exact-law sampler for graphical beta marginals.

Input JSON keys: n (vertices 0,...,n-1), edges, coloring
([[independent_set, rational_weight], ...]); optional b, samples, seed.
Certificate and Dirichlet parameters use rational arithmetic. Random samples
use stdlib floating gamma variates and independent signs, not exact arithmetic.
"""
from fractions import Fraction as F
import random
import math
import json
import sys

def certificate(n,edges,coloring,b=None):
    if type(n) is not int or n<1: raise ValueError("n must be a positive integer")
    E=set()
    for i,j in edges:
        if type(i) is not int or type(j) is not int or not (0<=i<n and 0<=j<n) or i==j:
            raise ValueError("edges must have two distinct vertices")
        E.add(tuple(sorted((i,j))))
    C={}
    for I,w in coloring:
        I=tuple(sorted(I));w=F(w)
        if any(type(j) is not int or not 0<=j<n for j in I) or len(set(I))!=len(I) or w<0:
            raise ValueError("invalid independent-set record")
        if any(i in I and j in I for i,j in E):
            raise ValueError("an indicated color contains an edge")
        if w: C[I]=C.get(I,F(0))+w
    total=sum(C.values(),F(0))
    for v in range(n):
        slack=sum((w for I,w in C.items() if v in I),F(0))-1
        if slack<0: raise ValueError("some vertex is covered less than once")
        if slack:
            for I,w in list(C.items()):
                if v not in I: continue
                take=min(w,slack)
                J=tuple(j for j in I if j!=v)
                C[I]-=take
                C[J]=C.get(J,F(0))+take
                slack-=take
                if not slack: break
            assert not slack
    b=total if b is None else F(b)
    if b<total: raise ValueError("b is below this certificate's total weight")
    if b>total: C[()]=C.get((),F(0))+b-total
    # Dirichlet parameter at a coordinate is half the original color weight.
    C={I:w/2 for I,w in C.items() if w}
    assert sum(C.values())==b/2
    for v in range(n):
        assert sum(w for I,w in C.items() if v in I)==F(1,2)
    return {"n":n,"b":b,"cover_weight":total,"parameters":sorted(C.items())}

def samples_from(cert,count=1,seed=None):
    if count<0: raise ValueError("sample count must be nonnegative")
    rng=random.Random(seed)
    for _ in range(count):
        variates=[(I,rng.gammavariate(float(w),1.0)) for I,w in cert["parameters"]]
        total=sum(v for I,v in variates)
        if not total: raise ArithmeticError("gamma sample underflowed in all coordinates")
        Y=[0.0]*cert["n"]
        for I,g in variates:
            for j in I: Y[j]+=g
        yield [(-1 if rng.getrandbits(1) else 1)*math.sqrt(float(cert["b"])*max(0,x/total))
               for x in Y]

def odd_cycle(d):
    if type(d) is not int or d<3 or d%2==0: raise ValueError("d must be odd and at least 3")
    q=(d-1)//2
    return (d,[(i,(i+1)%d) for i in range(d)],
            [[[(i+2*j)%d for j in range(q)],F(1,q)] for i in range(d)])

def json_value(v):
    if isinstance(v,F):return str(v)
    if isinstance(v,(tuple,list)):return [json_value(x) for x in v]
    if isinstance(v,dict):return {k:json_value(x) for k,x in v.items()}
    return v

def main():
    spec=json.load(sys.stdin,parse_float=F)
    count=spec.pop("samples",0);seed=spec.pop("seed",None)
    r=certificate(**spec)
    if count: r["draws"]=list(samples_from(r,count,seed))
    print(json.dumps(json_value(r),indent=2))

if __name__=="__main__":
    main()

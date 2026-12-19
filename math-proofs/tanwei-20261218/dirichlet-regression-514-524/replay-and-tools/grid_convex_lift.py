#!/usr/bin/env python3
"""Kuhn-grid interpolation of a finite catalogue of rational convex lifts.
Input: query, positive step, samples [{"point": [...], "value": [...]}],
optional origin. Every grid vertex uses the nearest sample in max norm,
ties broken by catalogue order. A query needs at most dimension+1 corners.
"""
from fractions import Fraction as F
import json
import sys


def rational(x):
    if isinstance(x,(float,bool)):
        raise ValueError("use exact integers or rational strings")
    return F(x)


def coords(a):
    return tuple(map(rational,a))


def distance(a,b):
    return max((abs(x-y) for x,y in zip(a,b)),default=F(0))


def grid_lift(query,step,samples,origin=None):
    q=coords(query); n=len(q); h=rational(step)
    S=[(coords(a["point"]),coords(a["value"])) for a in samples]
    p=coords(origin) if origin is not None else (F(0),)*n
    if h<=0 or len(p)!=n or not S or not n:
        raise ValueError("bad grid dimension, step, origin or empty catalogue")
    m=len(S[0][1])
    if not m or any(len(x)!=n or len(w)!=m for x,w in S):
        raise ValueError("inconsistent sample dimensions")
    T=[(v-r)/h for v,r in zip(q,p)]
    z=[x.numerator//x.denominator for x in T]
    T=[x-a for x,a in zip(T,z)]
    order=sorted(range(n),key=lambda j:(-T[j],j))
    cuts=[F(1)]+[T[j] for j in order]+[F(0)]
    partition={}; corners=[]
    for i in range(n+1):
        a=cuts[i]-cuts[i+1]
        if a:
            v=tuple(b+h*j for b,j in zip(p,z))
            k=min(range(len(S)),key=lambda k:(distance(v,S[k][0]),k))
            partition[k]=partition.get(k,F(0))+a
            corners.append({"grid_index":z[:],"sample":k,"coefficient":str(a)})
        if i<n:
            z[order[i]]+=1
    out=[sum((a*S[k][1][j] for k,a in partition.items()),F(0)) for j in range(m)]
    D=max(max(w[j] for _,w in S)-min(w[j] for _,w in S) for j in range(m))
    return {"value":list(map(str,out)),"corners":corners,
            "sample_coefficients":{str(k):str(a) for k,a in partition.items()},
            "active_radius":str(max(distance(q,S[k][0]) for k in partition)),
            "catalogue_diameter":str(D),"global_lipschitz_bound":str(n*D/h)}


def analyze(spec):
    return grid_lift(spec["query"],spec["step"],spec["samples"],spec.get("origin"))


if __name__=="__main__":
    if sys.argv[1:]==["--example"]:
        print(json.dumps({"query":["1/3","1/2"],"step":1,
                          "samples":[{"point":[0,0],"value":[1,0]},
                                     {"point":[0,1],"value":[0,1]},
                                     {"point":[1,1],"value":[1,1]}]}))
    else:
        print(json.dumps(analyze(json.load(sys.stdin)),indent=2))

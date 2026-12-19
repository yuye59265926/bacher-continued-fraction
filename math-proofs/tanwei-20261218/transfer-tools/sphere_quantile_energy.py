#!/usr/bin/env python3
"""Exact interval for the rank <=3 sphere-quantile energy upper formula.

JSON: {"gram":[[1,"-1/3",...],...],"edges":[[u,v,sign,length],...],
       "order":24,"ambient":3}.
Gram entries and lengths are integers or rational strings. Vertices are
zero-based. ambient=2 or 3; actual rank must not exceed it. The returned
formula_upper is an upper bound on the #488 transport limit. formula_lower
only brackets this particular candidate's value, NOT the transport limit.
"""
from fractions import Fraction as F
from math import comb
import json
import sys


def rat(x):
    if type(x) not in (str,int,F):
        raise ValueError("exact rational required")
    return F(x)


def atan_bracket(q,n=18):
    terms=[(-1)**k*F(1,(2*k+1)*q**(2*k+1)) for k in range(n)]
    a=sum(terms,F(0))
    b=a+(-1)**n*F(1,(2*n+1)*q**(2*n+1))
    return min(a,b),max(a,b)


def pi_bounds():
    a,b=atan_bracket(5)
    c,d=atan_bracket(239)
    return 16*a-4*d,16*b-4*c


def acos2_bounds(x,order=24):
    x=rat(x)
    if not -1<=x<=1 or type(order) is not int or order<1:
        raise ValueError("invalid cosine or positive integer order")
    if x==-1:
        lo,hi=pi_bounds()
        return lo*lo,hi*hi
    y=1-x
    def t(k):
        return F(2**(k+1),k*k*comb(2*k,k))*y**k
    p=sum((t(k) for k in range(1,order+1)),F(0))
    return p,p+t(order+1)/(1-y/2)


def psd_rank(rows):
    a=[list(map(rat,row)) for row in rows]
    n=len(a)
    if n<1 or any(len(row)!=n for row in a) or any(a[i][i]!=1 for i in range(n)):
        raise ValueError("nonempty square unit-diagonal Gram required")
    if any(a[i][j]!=a[j][i] for i in range(n) for j in range(i)):
        raise ValueError("symmetric Gram required")
    rank=0
    while a:
        if any(a[i][i]<0 for i in range(len(a))):
            raise ValueError("Gram is not PSD")
        p=next((i for i in range(len(a)) if a[i][i]>0),None)
        if p is None:
            if any(v for row in a for v in row):
                raise ValueError("Gram is not PSD")
            return rank
        q=[j for j in range(len(a)) if j!=p]
        a=[[a[i][j]-a[i][p]*a[p][j]/a[p][p] for j in q] for i in q]
        rank+=1
    return rank


def verify(spec):
    g=spec["gram"]
    rank=psd_rank(g)
    ambient=spec.get("ambient",3)
    order=spec.get("order",24)
    if type(ambient) is not int or ambient not in (2,3) or rank>ambient:
        raise ValueError("ambient 2 or 3 required, at least the Gram rank")
    acos2_bounds(1,order)
    lo=hi=F(0)
    for u,v,s,ell in spec["edges"]:
        if type(u) is not int or type(v) is not int or not 0<=u<len(g) or not 0<=v<len(g) or u==v:
            raise ValueError("invalid endpoints")
        if type(s) is not int or s not in (-1,1) or rat(ell)<=0:
            raise ValueError("invalid sign or length")
        a,b=acos2_bounds(s*rat(g[u][v]),order)
        lo+=a/rat(ell)
        hi+=b/rat(ell)
    lpi,upi=pi_bounds()
    a,b=(F(1,2),F(1,2)) if ambient==2 else ((lpi*lpi+3)/24,(upi*upi+3)/24)
    return {"formula_lower":str(lo*a/8),"formula_upper":str(hi*b/8),
            "certified_transport_limit_upper":str(hi*b/8),
            "gram_rank":rank,"ambient":ambient}


def tetrahedron(order=24):
    return {"gram":[[1 if i==j else "-1/3" for j in range(4)] for i in range(4)],
            "edges":[[i,j,-1,1] for i in range(4) for j in range(i+1,4)],
            "ambient":3,"order":order}


def main():
    if sys.argv[1:]==["--example"]:
        print(json.dumps(tetrahedron()))
    elif len(sys.argv)==1:
        print(json.dumps(verify(json.load(sys.stdin))))
    else:
        raise SystemExit("usage: sphere_quantile_energy.py [--example]")


if __name__=="__main__":
    main()

#!/usr/bin/env python3
"""Exact frame kurtosis/Stein certificates for finite angular equality.

Inputs: mode='frame', rational gram and optional probability weights;
or mode='negative_clique' / mode='doubled_clique', integer n.
Optional kurtosis = fourth moment / variance^2; moment_count asks for
the necessary variance-one moments *if* the certified threshold is met.
This checks structural consequences given angular equality; it does not
optimize angular directions or establish attainment from a positive test.
"""
from fractions import Fraction as F
from math import isqrt
import json
import sys


def rat(x):
    if type(x) not in (str,int,F):raise ValueError("exact rational required")
    return F(x)


def psd_rank(a):
    a=[list(r) for r in a]
    n=len(a)
    if not n or any(len(r)!=n for r in a) or any(a[i][i]!=1 for i in range(n)):
        raise ValueError("square unit-diagonal Gram required")
    if any(a[i][j]!=a[j][i] for i in range(n) for j in range(i)):
        raise ValueError("symmetric Gram required")
    d=0
    while a:
        if any(a[i][i]<0 for i in range(len(a))):raise ValueError("non-PSD Gram")
        j=next((i for i in range(len(a)) if a[i][i]>0),None)
        if j is None:
            if any(v for r in a for v in r):raise ValueError("non-PSD Gram")
            break
        b=[i for i in range(len(a)) if i!=j]
        a=[[a[x][y]-a[x][j]*a[j][y]/a[j][j] for y in b] for x in b]
        d+=1
    return d


def sphere_moments(d,N):
    d=rat(d)
    if d<1 or type(N) is not int or not 0<=N<=40:
        raise ValueError("dimension >=1 and 0..40 even moments required")
    out=[F(1)]
    for k in range(N):
        out.append(out[-1]*d*(2*k+1)/(2*k+d))
    return out


def sqrt_upper(x,digits=14):
    M=10**digits
    q=x*M*M
    k=isqrt(q.numerator//q.denominator)
    return F(k if F(k,M)**2==x else k+1,M)


def verify(spec):
    mode=spec.get("mode","frame")
    if mode=="frame":
        a=[list(map(rat,r)) for r in spec["gram"]]
    elif mode in ("negative_clique","doubled_clique"):
        n=spec["n"]
        if type(n) is not int or n<2:raise ValueError("n>=2 required")
        val=-F(1,n-1) if mode=="negative_clique" else F(0)
        a=[[F(1) if i==j else val for j in range(n)] for i in range(n)]
    else:raise ValueError("unknown mode")
    d=psd_rank(a)
    n=len(a)
    w=list(map(rat,spec.get("weights",[F(1,n)]*n)))
    if len(w)!=n or any(x<0 for x in w) or sum(w)!=1:
        raise ValueError("weights must be a probability vector")
    h=[sum((y*r*r for y,r in zip(w,L)),F(0)) for L in a]
    H=sum((x*y for x,y in zip(w,h)),F(0))
    threshold=3/(1+2*H)
    out={"gram_rank":d,"frame_potential":str(H),"effective_dimension":str(1/H),
         "leverage":[str(v) for v in h],"tight_on_full_span":H==F(1,d),
         "necessary_kurtosis":str(threshold),
         "boundary_moments_if_compatible":[str(v) for v in sphere_moments(1/H,spec.get("moment_count",4))]}
    if "kurtosis" in spec:
        kap=rat(spec["kurtosis"])
        if kap<threshold:
            out["status"]="strict_kurtosis_obstruction"
        elif kap==threshold:
            out["status"]="boundary_moment_rigidity" if all(v==H for v in h) else "boundary_leverage_obstruction"
        else:
            out["status"]="test_does_not_exclude_equality"
        if kap>=threshold and H==F(1,d) and d>=2:
            out["W1_over_std_upper_if_angular_equality"]=str(10*sqrt_upper(F(d+2,3)*(kap-threshold)))
    return out


def main():
    if sys.argv[1:]==["--example"]:
        print(json.dumps({"mode":"negative_clique","n":5,"kurtosis":"9/5"}))
    elif len(sys.argv)==1:
        print(json.dumps(verify(json.load(sys.stdin))))
    else:raise SystemExit("usage: frame_marginal_rigidity.py [--example]")


if __name__=="__main__":
    main()

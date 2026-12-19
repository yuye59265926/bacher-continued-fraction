#!/usr/bin/env python3
"""Exact Fourier midpoint lower certificates for all-negative equal K_n.

JSON fields: n (integer >=2, or "infty"), frequency (positive rational).
Output is a rigorous lower bound PER EDGE after the #488 fine-subdivision
limit, then n->infty if requested. "fourier_gain_proved" false does not
rule out other witnesses. mode="k4_quartic" invokes a separate polynomial
certificate; mode="clone" propagates an already certified finite bracket.
"""
import json
import sys
from fractions import Fraction as F
from math import comb, isqrt


def rat(x):
    if type(x) not in (int,str,F): raise ValueError("exact rational required")
    return F(x)


def root_bracket(x,digits=14):
    if x<0: raise ValueError("negative square root")
    M=10**digits
    T=x*M*M
    k=isqrt(T.numerator//T.denominator)
    a=F(k,M)
    return a,a if a*a==x else F(k+1,M)


def bessel(squared,order=32):
    x=rat(squared)/4
    if x<0 or type(order) is not int or order<1 or x>(order+2)**2:
        raise ValueError("nonnegative argument square and sufficiently many terms required")
    v=term=F(1)
    for k in range(1,order+1):
        term *= -x/(k*k)
        v += term
    w=v-term*x/(order+1)**2
    return min(v,w),max(v,w)


def square_lower(a,b):
    return min(a*a,b*b) if a*b>0 else F(0)


def angle2_lower(c,order=32):
    if not -1<=c<=1: raise ValueError("invalid cosine")
    x=1-c
    return sum((F(2**(k+1),k*k*comb(2*k,k))*x**k for k in range(1,order+1)),F(0))


def floorq(x,nd=14):
    K=10**nd
    return F(x.numerator*K//x.denominator,K)


def pi_bracket():
    def at(q):
        s=sum((F((-1)**k,(2*k+1)*q**(2*k+1)) for k in range(28)),F(0))
        return s,s+F(1,57*q**57)
    a,b=at(5);c,d=at(239)
    return 16*a-4*d,16*b-4*c


def fourier(n,t,order=32):
    t=rat(t)
    if t<=0 or (n!="infty" and (type(n) is not int or n<2)):
        raise ValueError("positive frequency and n>=2 or 'infty' required")
    b2=F(1,2) if n=="infty" else F(n-1,2*n)
    c2=1/(4*b2)
    L,U=bessel(b2*t*t,order)
    f=square_lower(L,U)
    if n!="infty": f=(n*f-1)/(n-1)
    gap=f-bessel(t*t,order)[1]
    d=F(0)
    if gap>0:
        S=min(F(1),(1-bessel(4*t*t,order)[0])/2)
        _,rS=root_bracket(S)
        lo,hi=0,10**11
        while lo+1<hi:
            m=(lo+hi)//2
            v=F(m,10**11)
            if t*rS*v+(t*v)**2/2<gap: lo=m
            else: hi=m
        d=F(lo,10**11)
    x=min(F(1),root_bracket(c2)[1]*(1-d*d))
    return {"per_edge_lower":str(floorq(angle2_lower(x)/4)),
            "squared_defect_lower":str(floorq(d*d)),
            "characteristic_gap_lower":str(floorq(gap)),
            "fourier_gain_proved":d>0}


def quartic_k4(delta=F(18818,10**7)):
    delta=rat(delta)
    g=F(3,64)-F(15,2)*delta
    if delta<0 or g<=0 or g*g<=F(73,128)*delta:
        raise ValueError("quartic defect not certified")
    x=root_bracket(F(2,3))[1]*(1-delta)
    a=angle2_lower(x)/4
    return {"per_edge_lower":str(floorq(a)),"total_lower":str(floorq(6*a)),
            "squared_defect_lower":str(delta)}


def clone(n,low,high,length=1):
    l,U,r=rat(low),rat(high),rat(length)
    if type(n) is not int or n<2 or not 0<=l<=U or r<=0:
        raise ValueError("invalid finite bracket or size")
    p,P=pi_bracket()
    b=P*P/(16*r)
    if l>b:
        raise ValueError("inconsistent lower bound above loop ceiling")
    U=min(b,U)
    return {"per_edge_infty_lower":str(l),
            "per_edge_infty_upper":str((1-F(1,n))*U+b/n)}


def verify(spec):
    mode=spec.get("mode","fourier")
    if mode=="fourier":
        return fourier(spec["n"],spec["frequency"],spec.get("order",32))
    if mode=="k4_quartic":
        return quartic_k4(spec.get("delta",F(18818,10**7)))
    if mode=="clone":
        return clone(spec["n"],spec["finite_lower"],spec["finite_upper"],spec.get("length",1))
    raise ValueError("unknown mode")


def main():
    if sys.argv[1:]==["--example"]:
        print(json.dumps({"n":"infty","frequency":"89/25"}))
    elif len(sys.argv)==1:
        print(json.dumps(verify(json.load(sys.stdin))))
    else:
        raise SystemExit("usage: exchangeable_arc_lower.py [--example]")


if __name__=="__main__":
    main()

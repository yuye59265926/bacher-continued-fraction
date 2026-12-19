#!/usr/bin/env python3
"""Exact rank of a uniform-square projection and kinetic interval for #492.

JSON mode rank: t,u,v exact rationals in [0,1]; returns F_t((1-t)u+t*v).
Mode energy (default): kind="arcsine" or kind="polynomial" with ascending
rational coefficients of the map Q. The trial endpoints have law Q(U)
independently, and the curve is retimed at constant RMS speed. Only for the
arcsine case does trial_energy/8 bound the #488 graph edge contribution.
"""
import json
import sys
from fractions import Fraction as F
from math import comb, factorial, isqrt


def rat(x):
    if type(x) not in (str,int,F): raise ValueError("exact rational required")
    return F(x)


def projection_rank(t,u,v):
    t,u,v=map(rat,(t,u,v))
    if any(x<0 or x>1 for x in (t,u,v)):
        raise ValueError("t,u,v must be in [0,1]")
    s=(1-t)*u+t*v
    a=max(t,1-t)
    b=1-a
    if not b: return s
    if s<=b: return s*s/(2*a*b)
    if s<=a: return (s-b/2)/a
    return 1-(1-s)**2/(2*a*b)


def pi_bounds():
    def at(n):
        a=sum((F((-1)**k,(2*k+1)*n**(2*k+1)) for k in range(28)),F(0))
        return a,a+F(1,57*n**57)
    a,b=at(5);c,d=at(239)
    M=10**29
    l,h=(16*a-4*d)*M,(16*b-4*c)*M
    return F(l.numerator//l.denominator,M),F(-((-h.numerator)//h.denominator),M)


def root(x,digits=18):
    M=10**digits
    x=max(F(0),x)
    s=x*M*M
    k=isqrt(s.numerator//s.denominator)
    a=F(k,M)
    return a, a if a*a==x else F(k+1,M)


def quant(a,b,digits=14):
    M=10**digits
    l,h=a*M,b*M
    return str(F(l.numerator//l.denominator,M)),str(F(-((-h.numerator)//h.denominator),M))


def coeffs(kind,coefficients=(),order=12):
    if kind=="polynomial":
        p=list(map(rat,coefficients))
        d=[k*x for k,x in enumerate(p) if k]
        w=[F(0)]*max(0,2*len(d)-1)
        for i,x in enumerate(d):
            for j,y in enumerate(d):
                w[i+j]+=x*y
        a=sum((x/(i+1) for i,x in enumerate(w)),F(0))
        sym=[x+(-1)**j*sum((w[k]*comb(k,j) for k in range(j,len(w))),F(0))
             for j,x in enumerate(w)]
        out=[(0,a,a)]
        out.extend((j+1,c,c) for j,x in enumerate(sym)
                   if (c:=-x*F(2,(j+1)*(j+3))))
        return out,F(0),F(1),F(1)
    if kind!="arcsine" or type(order) is not int or not 3<=order<=30:
        raise ValueError("arcsine order 3..30 or polynomial coefficients required")
    p,P=pi_bounds()
    out=[(0,F(1,2),F(1,2))]
    for k in range(1,order+1):
        b=F(2**(2*k+1),(2*k+1)*(2*k+3)*factorial(2*k))*(-1)**k
        a,A=b*p**(2*k),b*P**(2*k)
        out.append((2*k+1,min(a,A),max(a,A)))
    return out,P**(2*order+2)/(3*factorial(2*order+2)),p*p,P*P


def ranked_energy(kind="arcsine",coefficients=(),bins=256,order=12):
    if type(bins) is not int or bins<1: raise ValueError("positive integer bins required")
    c,R,scale_lo,scale_hi=coeffs(kind,coefficients,order)
    I=J=F(0)
    h=F(1,2*bins)
    for k in range(bins):
        a,b=k*h,(k+1)*h
        Hl=max(F(0),sum((l*b**n for n,l,u in c),F(0))-R)
        Hu=max(Hl,sum((u*a**n for n,l,u in c),F(0))+R)
        ml=mu=F(0)
        for n,l,u in c:
            w=(b**(n+1)-a**(n+1))/((n+1)*h)
            ml+=w*l
            mu+=w*u
        ml,mu=max(F(0),ml-R),max(F(0),mu+R)
        if not Hu: continue
        l,L=root(Hl)
        z,Z=root(Hu)
        _,q=root(mu)
        # Secant lower, Jensen upper for sqrt on one interval.
        I+=h*(ml+l*z)/(L+Z)
        J+=h*q
    if I>J: raise ArithmeticError("internal inverted interval")
    return 4*scale_lo*I*I/3,4*scale_hi*J*J/3


def verify(spec):
    mode=spec.get("mode","energy")
    if mode=="rank":
        return {"rank":str(projection_rank(spec["t"],spec["u"],spec["v"]))}
    if mode!="energy": raise ValueError("unknown mode")
    kind=spec.get("kind","arcsine")
    a,b=ranked_energy(kind,spec.get("coefficients",()),spec.get("bins",512),spec.get("order",12))
    out={"trial_energy":quant(a,b)}
    if kind=="arcsine":
        out["trial_circle_per_edge"]=quant(a/8,b/8)
        out["transport_per_edge_upper"]=quant(a/8,b/8)[1]
    return out


def main():
    if sys.argv[1:]==["--example"]:
        print(json.dumps({"mode":"energy","kind":"arcsine","bins":512,"order":12}))
    elif len(sys.argv)==1:
        print(json.dumps(verify(json.load(sys.stdin))))
    else:
        raise SystemExit("usage: rank_projection_connector.py [--example]")


if __name__=="__main__":
    main()

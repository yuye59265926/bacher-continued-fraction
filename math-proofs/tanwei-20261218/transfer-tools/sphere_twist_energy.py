#!/usr/bin/env python3
"""Rigorous S^2 latitude-twist trial energies for #490 (standard library).

JSON: {"cosine":"1/3","length":1,"epsilon":"3/5",
       "axis":["6/11","6/11","7/11"],"order":6}
cosine is the dot product of directions AFTER the endpoint twist from the
signed graph, not the Pearson correlation after arcsine conversion.
The interval brackets one trial path's energy/8. Only its upper endpoint
is an upper certificate for the true graph transport limit (sum edges).
"""
from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial
import json
import sys


ZERO=(0,0,0,0)
BDEF=(F(6,11),F(6,11),F(7,11))


def rat(x):
    if type(x) not in (str,int,F): raise ValueError("expected exact rational")
    return F(x)


def add(*p):
    out={}
    for q in p:
        for key,v in q.items(): out[key]=out.get(key,F(0))+v
    return {k:v for k,v in out.items() if v}


def scale(p,s):
    return {k:v*s for k,v in p.items() if v*s}


def mul(p,q):
    out={}
    for a,u in p.items():
        for b,v in q.items():
            key=tuple(i+j for i,j in zip(a,b))
            out[key]=out.get(key,F(0))+u*v
    return {k:v for k,v in out.items() if v}


def cross(a,b):
    return tuple(a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3] for i in range(3))


def dot(a,b):
    return sum((x*y for x,y in zip(a,b)),F(0))


def atan_bracket(q,n=30):
    a=sum(((-1)**k*F(1,(2*k+1)*q**(2*k+1)) for k in range(n)),F(0))
    b=a+(-1)**n*F(1,(2*n+1)*q**(2*n+1))
    return min(a,b),max(a,b)


@lru_cache(maxsize=1)
def pi_bounds():
    a,b=atan_bracket(5)
    c,d=atan_bracket(239)
    Q=10**34
    l,h=(16*a-4*d)*Q,(16*b-4*c)*Q
    return F(l.numerator//l.denominator,Q),F(-((-h.numerator)//h.denominator),Q)


def angle_square(c,K=35):
    c=rat(c)
    if not -1<=c<=1: raise ValueError("invalid cosine")
    p,P=pi_bounds()
    if c==-1: return p*p,P*P
    x=1-c
    def term(k): return F(2**(k+1),k*k*comb(2*k,k))*x**k
    v=sum((term(k) for k in range(1,K+1)),F(0))
    return v,v+term(K+1)/(1-x/2)


@lru_cache(maxsize=None)
def moment(i,j,k):
    """Bounds for E[u^i v^j w^k * (g'(u))^2] on the uniform unit sphere."""
    if i%2 or j%2 or k%2: return F(0),F(0)
    a,b=j//2,k//2
    n=a+b
    angular=F(factorial(2*a)*factorial(2*b),4**n*factorial(a)*factorial(b)*factorial(n))
    def beta(m):
        den=1
        for v in range(n+1): den*=i+2*m+2*v+1
        return F(2**n*factorial(n),den)
    p,P=pi_bounds()
    lo=hi=beta(0)*2
    M=20
    for m in range(1,M+1):
        val=beta(m)/factorial(2*m)
        if m%2: lo-=val*P**(2*m);hi-=val*p**(2*m)
        else: lo+=val*p**(2*m);hi+=val*P**(2*m)
    rem=beta(0)*P**(2*M+2)/factorial(2*M+2)
    return max(F(0),lo-rem)*p*p*angular/8,(hi+rem)*P*P*angular/8


def weighted_integral(p,eps):
    """Also integrates lambda^m=(eps*t*(1-t))^m over t in [0,1]."""
    lo=hi=F(0)
    weights={}
    for (m,i,j,k),coef in p.items():
        if i%2 or j%2 or k%2: continue
        if m not in weights: weights[m]=eps**m*F(factorial(m)**2,factorial(2*m+1))
        c=coef*weights[m]
        a,b=moment(i,j,k)
        lo+=min(c*a,c*b)
        hi+=max(c*a,c*b)
    return lo,hi


@lru_cache(maxsize=64)
def twist_integrals(eps,axis=BDEF,order=6):
    eps=rat(eps)
    axis=tuple(map(rat,axis))
    if len(axis)!=3 or dot(axis,axis)!=1:
        raise ValueError("axis must be exactly a unit rational triple")
    if abs(eps)>1 or type(order) is not int or not 1<=order<=8:
        raise ValueError("abs(epsilon)<=1 and 1<=order<=8 required")
    x=({(0,1,0,0):F(1)},{(0,0,1,0):F(1)},{(0,0,0,1):F(1)})
    def lin(a): return add(*(scale(f,c) for f,c in zip(x,a)))
    l=(0,0,-1)
    bp=dot(axis,l)
    q=tuple(bp*c for c in axis)
    r=tuple(F(v)-c for v,c in zip(l,q))
    s=cross(axis,l)
    p=lin(axis)
    W=lin((0,-axis[2],axis[1]))
    if eps==0:
        B=mul(mul(p,p),W)
        Jlo,Jhi=weighted_integral(mul(B,B),F(0))
        Klo,Khi=moment(0,2,0)
        return Klo,Khi,Jlo,Jhi
    q0=lin((0,-q[2],q[1]))
    q1=lin((0,-r[2],r[1]))
    q2=lin((0,-s[2],s[1]))
    z0=lin(s)
    z1=lin(cross(axis,s))
    lam={(1,0,0,0):F(1)}
    Z=mul(lam,mul(p,p))
    cs,sn={ZERO:F(1)},{}
    power={ZERO:F(1)}
    for k in range(1,order+1):
        power=mul(power,Z)
        new=scale(power,F((-1)**(k//2),factorial(k)))
        if k%2: sn=add(sn,new)
        else: cs=add(cs,new)
    L=add(q0,mul(q1,cs),mul(q2,sn),
          scale(mul(mul(lam,mul(p,W)),add(mul(z0,cs),mul(z1,sn))),2))
    Klo,Khi=weighted_integral(mul(L,L),eps)
    rad=abs(eps)/4
    E=(2+4*rad)*rad**(order+1)/factorial(order+1)
    _,pi_hi=pi_bounds()
    err=E*(2+4*rad+E)*pi_hi*pi_hi/4
    B=mul(mul(p,p),W)
    Jlo,Jhi=weighted_integral(mul(B,B),F(0))
    return max(F(0),Klo-err),Khi+err,Jlo,Jhi


def quant(a,b,digits=15):
    Q=10**digits
    l,h=a*Q,b*Q
    return str(F(l.numerator//l.denominator,Q)),str(F(-((-h.numerator)//h.denominator),Q))


def verify(spec):
    u,v=angle_square(spec["cosine"])
    t=rat(spec.get("length",1))
    eps=rat(spec.get("epsilon","3/5"))
    if t<=0: raise ValueError("positive edge length required")
    k,K,j,J=twist_integrals(eps,tuple(spec.get("axis",BDEF)),spec.get("order",6))
    low,high=quant((u*k+eps*eps*j/3)/(8*t),(v*K+eps*eps*J/3)/(8*t))
    return {"trial_formula_lower":low,"trial_formula_upper":high,
            "transport_edge_upper_contribution":high,"K_average":quant(k,K),"J":quant(j,J)}


def example():
    return {"cosine":"1/3","length":1,"epsilon":"3/5",
            "axis":["6/11","6/11","7/11"],"order":6}


def main():
    if sys.argv[1:]==["--example"]: print(json.dumps(example()))
    elif len(sys.argv)==1: print(json.dumps(verify(json.load(sys.stdin))))
    else: raise SystemExit("usage: sphere_twist_energy.py [--example]")


if __name__=="__main__":
    main()

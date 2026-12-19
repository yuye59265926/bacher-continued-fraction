#!/usr/bin/env python3
"""Verify a rational quartic projection witness and bound any marginal coupling.

A spans the prescribed linear space. A SOS certificate says
constant + sum_i(quartic_i*(Ax)_i**4 + quadratic_i*(Ax)_i**2) >= 0.
Input the SOS form exactly as weights and sparse quadratic monomials, listed
[weight, [[coefficient, exponent_vector], ...]]. Input common second/fourth/sixth
moments, support_radius, and optional bits. No numerical SDP is solved.
Running without redirected JSON prints the built-in rank-five example.
"""
from fractions import Fraction as F
from itertools import product
import sys
import json
from math import isqrt

def add(P,Q,scale=F(1)):
    for u,c in Q.items():
        P[u]=P.get(u,F(0))+scale*c
        if not P[u]: del P[u]
    return P

def mul(P,Q):
    vals={}
    for a,x in P.items():
        for b,y in Q.items():
            t=tuple(i+j for i,j in zip(a,b))
            vals[t]=vals.get(t,F(0))+x*y
    return {k:v for k,v in vals.items() if v}

def inverse(A):
    r=[row+[F(i==j) for j in range(len(A))] for i,row in enumerate(A)]
    n=len(A)
    for j in range(n):
        k=next((k for k in range(j,n) if r[k][j]),None)
        if k is None: raise ValueError("basis must have full column rank")
        r[k],r[j]=r[j],r[k]
        z=r[j][j]; r[j]=[x/z for x in r[j]]
        for i in range(n):
            if i!=j and r[i][j]:
                z=r[i][j];r[i]=[x-z*y for x,y in zip(r[i],r[j])]
    return [x[n:] for x in r]

def dot(x,y): return sum((a*b for a,b in zip(x,y)),F(0))

def certificate(basis,quartic,quadratic,constant,squares,moments,support_radius,bits=24):
    A=[list(map(F,row)) for row in basis]
    if not A or not A[0] or any(len(row)!=len(A[0]) for row in A):
        raise ValueError("basis must have consistent positive dimensions")
    n=len(A);r=len(A[0]);rad=F(support_radius)
    if len(quartic)!=n or len(quadratic)!=n or rad<=0:
        raise ValueError("output dimension and support radius must match")
    if type(bits) is not int or bits<1: raise ValueError("bits must be positive")
    qs=list(map(F,quartic));ls=list(map(F,quadratic));c=F(constant)
    m2,m4,m6=map(F,moments)
    exps=[tuple(int(i==j) for i in range(r)) for j in range(r)]
    Z=(0,)*r
    check={Z:c} if c else {}
    for row,a,b in zip(A,qs,ls):
        P={v:z for v,z in zip(exps,row) if z}
        P=mul(P,P);add(check,P,b);add(check,mul(P,P),a)
    for a,terms in squares:
        a=F(a)
        if a<0: raise ValueError("SOS coefficients must be nonnegative")
        P={}
        for c0,e in terms:
            if len(e)!=r or any(type(j) is not int or j<0 for j in e) or sum(e)>2:
                raise ValueError("illegal quadratic monomial")
            add(P,{tuple(e):F(c0)})
        add(check,mul(P,P),-a)
    if check: raise ValueError("the exact SOS identity failed")
    At=list(zip(*A));G=inverse([[dot(u,v) for v in At] for u in At])
    leverage=[dot(row,[dot(g,row) for g in G]) for row in A]
    bound=max(max(leverage)*n*rad*rad,rad*rad)
    X=max(1,isqrt(bound.numerator//bound.denominator))
    if X*X<bound: X+=1
    deficit=-(c+m4*sum(qs)+m2*sum(ls))
    grad2=sum(16*q*q*m6+16*q*l*m4+4*l*l*m2 for q,l in zip(qs,ls))
    if grad2<0: raise ValueError("inconsistent supplied marginal moments")
    H=max(max(abs(l),abs(6*q*X*X+l)) for q,l in zip(qs,ls))
    lo=F(0);hi=max(F(1),n*rad*rad)
    if deficit>0:
        for _ in range(bits):
            u=(lo+hi)/2
            v=deficit-H*u
            if v>0 and grad2*u<v*v: lo=u
            else: hi=u
    return dict(identity=True,ambient_dimension=n,column_dimension=r,
                expected_witness_deficit=deficit,gradient_square=grad2,
                curvature_remainder=H,projected_coordinate_bound=X,
                squared_residual_lower=lo)

def example():
    A=[[0,F(1,2),*(F(s,2) for s in tail)] for tail in product((-1,1),repeat=3)]
    for j in range(1,5):
        for sign in (-1,1):
            row=[F(0)]*5; row[0]=F(3,5);row[j]=F(4*sign,5);A.append(row)
    z=F(16,9)
    W=[F(163,243),F(80,243)]; K=[F(2),F(5,2)]
    B1=dot(W,K);B2=dot(W,[u*u for u in K])
    assert B2==F(3,2)*z*z
    b=[-(2+4*B1)*(1+z), (2+4*B1)*z-4*B1-8*B2]
    es=[[0]*5 for _ in range(5)]
    for i,s in enumerate(es):s[i]=2
    pieces=[]
    for w,k in zip(W,K):
        pieces.append([w,[[1,es[0]],[-1-2*k,[0]*5]]+[[k/2,s] for s in es[1:]]])
    for j in range(1,5):
        e=[0]*5;e[0]=e[j]=1
        pieces.append([(6*z-4*B1)/4,[[1,e]]])
    return dict(basis=A,quartic=[2*z*z/8]*8+[(1+z)**2/8]*8,
                quadratic=[b[1]/8]*8+[b[0]/8]*8,constant=1+4*B1+4*B2,
                squares=pieces,moments=[1,2,5],support_radius=2)

def main():
    request=example() if sys.stdin.isatty() else json.loads(sys.stdin.read() or "null",parse_float=F)
    out=certificate(**(request if request is not None else example()))
    print(json.dumps({k:str(v) if isinstance(v,F) else v for k,v in out.items()},indent=2))
if __name__=="__main__":
    main()

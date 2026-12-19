#!/usr/bin/env python3
"""Finite projection null-perturbation certificates, #496.

Input {"mode":"simplex","n":4,"moment_order":3} (negative K_n) or
{"mode":"normals","normals":[[...],...],"moment_order":3} in ambient R^d.
Builds exact rational data for a positive law with radial-looking tested
projections but no radial extension of its 1D marginal in that dimension.
Pass generated JSON back as {"certificate":...} to verify.
"""
import json
import sys
from fractions import Fraction as F
from math import factorial, prod


def rat(x):
    if type(x) not in (str,int,F):raise ValueError("exact rational required")
    return F(x)


def dot(a,b):
    return sum((x*y for x,y in zip(a,b)),F(0))


def templates(spec):
    m=spec.get("moment_order",3)
    if type(m) is not int or not 1<=m<=16:
        raise ValueError("moment_order must be in 1..16 for this verifier")
    mode=spec.get("mode","simplex")
    if mode=="simplex":
        n=spec.get("n",4)
        if type(n) is not int or n<4:
            raise ValueError("simplex needs n>=4")
        directions=[]
        for i in range(n):
            for j in range(i+1,n):
                s,t=[k for k in range(n) if k not in (i,j)][:2]
                normal=tuple(F((k==s)-(k==t)) for k in range(n))
                assert not normal[i] and not normal[j] and sum(normal)==0
                directions.append(normal)
        normals=directions
        dim=n-1
        u=tuple(F(2*i-n+1) for i in range(n))
    elif mode=="normals":
        normals=[tuple(map(rat,v)) for v in spec["normals"]]
        if not normals: raise ValueError("nonempty normal list required")
        dim=len(normals[0])
        if dim<3 or any(len(v)!=dim or not any(v) for v in normals):
            raise ValueError("nonzero normal vectors in dimension >=3 required")
        for t in range((dim-1)*len(normals)+1):
            u=tuple(F(t**i) for i in range(dim))
            if all(dot(v,u) for v in normals):break
        else: raise ArithmeticError("unexpected root count violation")
    else:
        raise ValueError("unknown mode")
    normals=normals+[normals[0]]*max(0,m+1-len(normals))
    k=len(normals)
    hpow=2*k+1
    D=2*hpow+2*k
    g0=F(factorial(2*k))*prod(dot(v,u)**2 for v in normals)
    G=F((1+len(u))**hpow)*sum(map(abs,u))**(2*k)*F(factorial(D),factorial(D-2*k))*prod(
            max(map(abs,v))**2 for v in normals)
    if not 0<g0<=G:raise ArithmeticError("bad derivative scale")
    a=g0/4
    factor=rat(spec.get("baseline_factor",2))
    if factor<2:raise ValueError("baseline_factor must be >=2")
    B=factor*G
    intervals=[(F(1,2)+F(i,4*(m+1)),F(1,2)+F(i,4*(m+1))+F(1,8*(m+1)))
               for i in range(m+1)]
    return m,dim,tuple(normals),u,hpow,g0,G,B,a,intervals


def moments_matrix(dim,I):
    return [[(y**(2*j+dim)-x**(2*j+dim))/(2*j+dim) for x,y in I] for j in range(len(I))]


def solve(A,v):
    a=[list(row)+[rhs] for row,rhs in zip(A,v)]
    n=len(a)
    for i in range(n):
        j=next(j for j in range(i,n) if a[j][i])
        a[i],a[j]=a[j],a[i]
        q=a[i][i]
        a[i]=[v/q for v in a[i]]
        for j in range(n):
            if j!=i and a[j][i]:
                q=a[j][i]
                a[j]=[x-q*y for x,y in zip(a[j],a[i])]
    return [row[-1] for row in a]


def build(spec):
    m,d,v,u,hpow,g0,G,B,a,I=templates(spec)
    A=moments_matrix(d,I)
    eps=F(1,4);halves=2
    while True:
        if 2*G*eps*eps<=g0:
            w=[(B+a)*eps**(d+2*j)/(d+2*j) for j in range(m+1)]
            c=solve(A,w)
            if all(2*abs(x)<=G for x in c):break
        eps/=2;halves+=1
    cert={"spec":spec,"epsilon":str(eps),"annular_corrections":[str(x) for x in c]}
    report=verify(cert)
    return {"certificate":cert,"report":report}


def verify(cert):
    m,d,v,u,hpow,g0,G,B,a,I=templates(cert["spec"])
    eps=rat(cert["epsilon"])
    c=list(map(rat,cert["annular_corrections"]))
    if not 0<eps<=F(1,4) or 2*G*eps*eps>g0:
        raise ValueError("core outside certified positivity radius")
    if len(c)!=m+1 or any(2*abs(x)>G for x in c):
        raise ValueError("wrong or excessive annular corrections")
    if any(dot(row,c)!=(B+a)*eps**(d+2*j)/(d+2*j)
           for j,row in enumerate(moments_matrix(d,I))):
        raise ValueError("radial moment equations do not match")
    H=(B+a)*eps**d+sum(abs(t)*(b**d-r**d) for t,(r,b) in zip(c,I))
    return {"dimension":d,"ambient_dimension":len(u),"even_derivative_order":2*len(v),
            "cutoff_power":hpow,"moments_match_through_degree":2*m,
            "bump_direction":list(map(str,u)),
            "normals":[list(map(str,w)) for w in v],
            "core_negative_radial_level":str(-a),"outer_baseline_level":str(B),
            "shells":[list(map(str,w)) for w in I],
            "radial_unit_ball_total_variation_upper":str(H/(2*B)),
            "actual_unit_ball_total_variation_upper":str((G+H)/(2*B)),
            "elliptope_example":"negative_complete_graph" if cert["spec"].get("mode","simplex")=="simplex" else None}


def main():
    if sys.argv[1:]==["--example"]:
        print(json.dumps({"mode":"simplex","n":4,"moment_order":3}))
    elif len(sys.argv)==1:
        v=json.load(sys.stdin)
        print(json.dumps(verify(v["certificate"]) if "certificate" in v else build(v)))
    else:raise SystemExit("usage: marginal_projection_counter.py [--example]")


if __name__=="__main__":
    main()

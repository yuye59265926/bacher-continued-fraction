#!/usr/bin/env python3
"""Endpoint Abel obstruction by polynomial densities, #500.

Input odd ambient sphere dimension >=7 and half_moment_order.
Outputs exact coefficients in y=1-x^2 for a positive polynomial density,
matching the sphere coordinate moments through the requested degree.
Certifies negative inward Abel-tail derivative at a rational t=delta.
Pass {"certificate":...} to verify without optimization or floats.
"""
import json
import sys
from fractions import Fraction as F
from math import comb,factorial,prod


def rat(x):
    if type(x) not in (int,str,F):raise ValueError("exact rational required")
    return F(x)


def params(spec):
    d=spec.get("sphere_dimension",7)
    m=spec.get("half_moment_order",3)
    if type(d) is not int or d<7 or d%2!=1 or type(m) is not int or not 1<=m<=24:
        raise ValueError("odd dimension >=7 and moment order 1..24 required")
    s=(d-3)//2
    c=F(factorial(2*s+1),2**(2*s+1)*factorial(s)**2)
    z=F(1,2*(2*s-3)*(2*s-1))
    return d,m,s,c,z


def I(j,s):
    return F(2**(s+1)*factorial(s),prod(2*j+2*k+1 for k in range(s+1)))


def solve(A,b):
    a=[list(row)+[rhs] for row,rhs in zip(A,b)]
    n=len(a)
    for i in range(n):
        j=next(j for j in range(i,n) if a[j][i])
        a[i],a[j]=a[j],a[i]
        t=a[i][i];a[i]=[x/t for x in a[i]]
        for j in range(n):
            if j!=i and a[j][i]:
                t=a[j][i];a[j]=[x-t*y for x,y in zip(a[j],a[i])]
    return [r[-1] for r in a]


def angular_coeffs(s,c,z,d,b):
    h=[F(0)]*(s+2+len(b)-1)
    h[s]=c
    h[s-1]=-2*c*d
    h[s-2]=c*(1+z)*d*d
    for j,w in enumerate(b):
        for l in range(j+1):
            h[s+1+l]+=w*(-1)**l*comb(j,l)
    z0=F(1);out=F(0)
    for j,v in enumerate(h):
        if j:z0*=F(2*j,2*j-1)
        out+=v*z0*d**j
    return h,out


def verify(cert):
    D,m,s,c,z=params(cert["spec"])
    d=rat(cert["delta"])
    b=list(map(rat,cert["repair_coefficients"]))
    if not 0<d<=F(1,4) or len(b)!=m+1:
        raise ValueError("invalid endpoint scale or repair size")
    B=sum(map(abs,b),F(0))
    if B>c/8 or 16*B*d>c*z:
        raise ValueError("positivity not certified")
    for j in range(m+1):
        if sum(w*I(i+j,s+1) for i,w in enumerate(b))!=2*c*d*I(j,s-1)-c*d*d*(1+z)*I(j,s-2):
            raise ValueError("moment compensation mismatch")
    h,K=angular_coeffs(s,c,z,d,b)
    if K>=0:raise ValueError("Abel-tail derivative is not certified negative")
    return {"matched_degree":2*m,"variance":str(F(1,D)),"cutoff_degree_y":len(h)-1,
            "density_coefficients_y":list(map(str,h)),"inward_abel_location":str(d),
            "sqrt_t_times_inward_tail_derivative":str(K),
            "no_radial_extension":True}


def build(spec):
    D,m,s,c,z=params(spec)
    A=[[I(i+j,s+1) for i in range(m+1)] for j in range(m+1)]
    d=F(1,4)
    for k in range(256):
        b=solve(A,[2*c*d*I(j,s-1)-c*d*d*(1+z)*I(j,s-2) for j in range(m+1)])
        B=sum(map(abs,b),F(0))
        if B<=c/8 and 16*B*d<=c*z and angular_coeffs(s,c,z,d,b)[1]<0:
            cert={"spec":spec,"delta":str(d),"repair_coefficients":list(map(str,b))}
            return {"certificate":cert,"report":verify(cert)}
        d/=2
    raise ValueError("could not certify with supported dyadic search")


def main():
    if sys.argv[1:]==["--example"]:
        print(json.dumps({"sphere_dimension":7,"half_moment_order":3}))
    elif len(sys.argv)==1:
        d=json.load(sys.stdin)
        print(json.dumps(verify(d["certificate"]) if "certificate" in d else build(d)))
    else:raise SystemExit("usage: boundary_abel_obstruction.py [--example]")


if __name__=="__main__":
    main()

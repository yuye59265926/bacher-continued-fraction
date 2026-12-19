#!/usr/bin/env python3
"""Exact positive density perturbation and a two-dimensional radial tail obstruction.

Input: odd sphere dimension >=3, half_moment_order, bump_power, and a
positive rational amplitude. Output rational certificate (baseline, bump,
compensating moments) giving a symmetric density with the same requested
moments but with increasing Abel radial tail. Re-verify via {"certificate":...}.
The density is C^(bump_power-1) in the interior if bump_power>=1.
"""
import json
import sys
from fractions import Fraction as F
from math import comb,factorial,isqrt


def rat(x):
    if type(x) not in (int,str,F):raise ValueError("exact rational required")
    return F(x)


def unpack(spec):
    D=spec.get("sphere_dimension",3)
    M=spec.get("half_moment_order",4)
    P=spec.get("bump_power",1)
    A=rat(spec.get("amplitude","1/10"))
    if type(D) is not int or D<3 or D%2!=1:
        raise ValueError("odd sphere ambient dimension at least 3 required")
    if type(M) is not int or not 1<=M<=24 or type(P) is not int or not 0<=P<=20 or A<=0:
        raise ValueError("1..24 moment order, 0..20 regularity and positive amplitude required")
    s=(D-3)//2
    C=F(factorial(2*s+1),2**(2*s+1)*factorial(s)**2)
    a=F(1,4)
    I=[(F(1,16)+F(i,16*(M+1)),F(1,16)+F(i,16*(M+1))+F(1,32*(M+1)))
       for i in range(M+1)]
    return D,M,P,A,s,C,a,I


def bm(a,b,P,j):
    """Integral x^(2j) times rescaled z^P (1-z)^P on [a,b]."""
    h=b-a
    return h*sum((comb(2*j,k)*a**(2*j-k)*h**k*F(factorial(P+k)*factorial(P),
                        factorial(2*P+k+1)) for k in range(2*j+1)),F(0))


def solve(A,b):
    m=[list(row)+[v] for row,v in zip(A,b)]
    n=len(m)
    for i in range(n):
        j=next(j for j in range(i,n) if m[j][i])
        m[i],m[j]=m[j],m[i]
        v=m[i][i]
        m[i]=[x/v for x in m[i]]
        for j in range(n):
            if j!=i and m[j][i]:
                w=m[j][i]
                m[j]=[x-w*y for x,y in zip(m[j],m[i])]
    return [row[-1] for row in m]


def dot(a,b):
    return sum((x*y for x,y in zip(a,b)),F(0))


def sqrt_down(x,Q=10**40):
    z=x*Q*Q
    return F(isqrt(z.numerator//z.denominator),Q)


def verify(cert):
    D,M,P,A,s,C,a,I=unpack(cert["spec"])
    d=rat(cert["delta"])
    c=tuple(map(rat,cert["compensation"]))
    if not 0<d<=F(1,16) or D*D*d>=A*A/(256*8**(2*P)):
        raise ValueError("bump width does not certify increasing Abel tail")
    base=C*F(63,64)**s
    if len(c)!=M+1 or any(2*abs(x)>base for x in c):
        raise ValueError("compensation may not preserve positivity")
    for j in range(M+1):
        if dot(c,[bm(l,u,P,j) for l,u in I])!=-A*bm(a,a+d,P,j):
            raise ValueError("moment repair mismatch")
    low= A*sqrt_down(d)/(16*8**P)-D*d
    return {"negative_radial_extension_test":True,"matched_degree":2*M,
            "baseline_coefficient":str(C),"baseline_power":s,
            "variance":str(F(1,D)),"correcting_intervals":[[str(l),str(u)] for l,u in I],
            "abel_locations":[str(a-d),str(a)],"abel_increase_lower_rounded":str(max(F(0),low)),
            "tv_upper":str(A*bm(a,a+d,P,0)+sum(abs(w)*bm(l,u,P,0) for w,(l,u) in zip(c,I))),
            "uniform_difference_upper":str(max([A]+list(map(abs,c)))/4**P)}


def build(spec):
    D,M,P,A,s,C,a,I=unpack(spec)
    mat=[[bm(l,u,P,j) for l,u in I] for j in range(M+1)]
    d=F(1,16)
    while True:
        if D*D*d<A*A/(256*8**(2*P)):
            c=solve(mat,[-A*bm(a,a+d,P,j) for j in range(M+1)])
            if all(2*abs(x)<=C*F(63,64)**s for x in c):break
        d/=2
    cert={"spec":spec,"delta":str(d),"compensation":[str(x) for x in c]}
    return {"certificate":cert,"report":verify(cert)}


def main():
    if sys.argv[1:]==["--example"]:
        print(json.dumps({"sphere_dimension":3,"half_moment_order":4,"bump_power":1}))
    elif len(sys.argv)==1:
        d=json.load(sys.stdin)
        print(json.dumps(verify(d["certificate"]) if "certificate" in d else build(d)))
    else:raise SystemExit("usage: abel_moment_obstruction.py [--example]")


if __name__=="__main__":
    main()

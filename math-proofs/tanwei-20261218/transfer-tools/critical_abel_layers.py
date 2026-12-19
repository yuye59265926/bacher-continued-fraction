#!/usr/bin/env python3
"""Critical C^(1/2) Abel-tail obstruction with dyadic layers, #499.

Input: odd sphere_dimension >=3, half_moment_order, positive rational
amplitude. Sum many disjoint rescaled quadratic bumps with critical
Holder control; their moments use geometric sums, not per-layer sampling.
Output exact compensations, Holder norm bound, and a strictly positive
Abel-tail difference. Re-verify with {"certificate":...}.
"""
from fractions import Fraction as F
from math import comb,factorial
import sys
import json
if hasattr(sys,"set_int_max_str_digits"):sys.set_int_max_str_digits(0)


def rat(x):
    if type(x) not in (int,str,F):raise ValueError("exact rational required")
    return F(x)


def params(spec):
    D=spec.get("sphere_dimension",3)
    m=spec.get("half_moment_order",3)
    A=rat(spec.get("amplitude","1/4"))
    if type(D) is not int or D<3 or D%2!=1 or type(m) is not int or not 1<=m<=20 or A<=0:
        raise ValueError("odd sphere dimension >=3, 1..20 moments, positive amplitude required")
    s=(D-3)//2
    C=F(factorial(2*s+1),2**(2*s+1)*factorial(s)**2)
    slope=F(1,3) if D==3 else F(D-2,4)
    I=[(F(1,16)+F(i,16*(m+1)),F(1,16)+F(i,16*(m+1))+F(1,32*(m+1)))
       for i in range(m+1)]
    return D,m,A,s,C,slope,I


def bump_moment(l,u,j):
    return (u-l)*sum((comb(2*j,k)*l**(2*j-k)*(u-l)**k/F((k+2)*(k+3))
                     for k in range(2*j+1)),F(0))


def sum_moment(A,s0,J,j):
    a=F(1,4)
    out=F(0)
    for k in range(2*j+1):
        Ik=sum((F(comb(k,l),(l+2)*(l+3)) for l in range(k+1)),F(0))
        q=2*k+3
        G=F(1,2**(s0*q))*(1-F(1,2**(q*J)))/(1-F(1,2**q))
        out+=comb(2*j,k)*a**(2*j-k)*Ik*G
    return A*out


def solve(A,v):
    a=[list(row)+[rhs] for row,rhs in zip(A,v)]
    n=len(a)
    for i in range(n):
        j=next(j for j in range(i,n) if a[j][i])
        a[i],a[j]=a[j],a[i]
        b=a[i][i];a[i]=[x/b for x in a[i]]
        for j in range(n):
            if j!=i and a[j][i]:
                b=a[j][i];a[j]=[x-b*y for x,y in zip(a[j],a[i])]
    return [r[-1] for r in a]


def verify(cert):
    D,m,A,s,C,slope,I=params(cert["spec"])
    J,s0=cert["layers"],cert["scale_exponent"]
    if type(J) is not int or not 1<=J<=12000 or type(s0) is not int or not 2<=s0<=500:
        raise ValueError("unsupported layer count or scale exponent")
    if J*A/192<=slope:
        raise ValueError("not enough layers for positive Abel-tail difference")
    c=list(map(rat,cert["compensation"]))
    if len(c)!=m+1 or any(2*abs(x)>C*F(63,64)**s or abs(x)>A*(u-l)
                         for x,(l,u) in zip(c,I)):
        raise ValueError("compensation not certified positive and Holder-small")
    for j in range(m+1):
        if sum((w*bump_moment(l,u,j) for w,(l,u) in zip(c,I)),F(0))!=-sum_moment(A,s0,J,j):
            raise ValueError("wrong moment compensation")
    tau=F(1,4**(s0+J-1))
    return {"abel_increase_lower":str(tau*(J*A/192-slope)),
            "critical_holder_norm_upper":str(3*A),"matched_degree":2*m,
            "left_abel_location":str(F(1,4)-tau),"right_abel_location":"1/4",
            "largest_layer":str(F(1,4**s0)),"smallest_layer":str(tau),
            "sphere_baseline_coefficient":str(C),"sphere_baseline_power":s,
            "repairs":[[str(l),str(u)] for l,u in I]}


def build(spec):
    D,m,A,s,C,slope,I=params(spec)
    size=192*slope/A
    J=size.numerator//size.denominator+1
    if J>12000:raise ValueError("amplitude would require too many exact layers for this tool")
    mat=[[bump_moment(l,u,j) for l,u in I] for j in range(m+1)]
    for s0 in range(2,501):
        c=solve(mat,[-sum_moment(A,s0,J,j) for j in range(m+1)])
        if all(2*abs(x)<=C*F(63,64)**s and abs(x)<=A*(u-l) for x,(l,u) in zip(c,I)):
            cert={"spec":spec,"layers":J,"scale_exponent":s0,"compensation":[str(x) for x in c]}
            return {"certificate":cert,"report":verify(cert)}
    raise ValueError("could not fit compensations at supported exponents")


def main():
    if sys.argv[1:]==["--example"]:
        print(json.dumps({"sphere_dimension":3,"half_moment_order":3,"amplitude":"1/4"}))
    elif len(sys.argv)==1:
        d=json.load(sys.stdin)
        print(json.dumps(verify(d["certificate"]) if "certificate" in d else build(d)))
    else:raise SystemExit("usage: critical_abel_layers.py [--example]")


if __name__=="__main__":
    main()

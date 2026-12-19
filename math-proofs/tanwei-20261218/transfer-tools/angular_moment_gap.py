#!/usr/bin/env python3
"""Rigorous moment-based angular edge defect, #498 (standard library).

Input support is normalized to [-1,1]. moments_even=[1,E X²,E X⁴,...]
must be exact. angle_min is a rational lower bound on the original edge
angle, in (0,3], or supply negative_cycle_edges>=2 for a graph bound.
Witness polynomial is nonnegative on [0,(18/angle_min)^2]; verify via
Bernstein coefficients or supply an explicit interval SOS identity.
We verify the moment inequality conditional on the supplied exact moments.
"""
import json
import sys
from fractions import Fraction as F
from math import comb


def rat(x):
    if type(x) not in (str,int,F):raise ValueError("exact rational required")
    return F(x)


def add(a,b):
    n=max(len(a),len(b));c=[F(0)]*n
    for i,x in enumerate(a):c[i]+=x
    for i,x in enumerate(b):c[i]+=x
    return c


def mul(a,b):
    if not a or not b:return []
    c=[F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):c[i+j]+=x*y
    return c


def trim(p):
    while p and not p[-1]:p.pop()
    return p


def checked_polynomial(spec,B):
    p=trim(list(map(rat,spec["polynomial"])))
    if not p:raise ValueError("nonzero witness polynomial required")
    BB=B*B
    if "squares" in spec:
        q=[]
        for a,typ,co in spec["squares"]:
            a=rat(a)
            if a<0 or typ not in ("one","t","right","both"):
                raise ValueError("bad square weight or interval factor")
            f=list(map(rat,co));u=mul(f,f)
            factors={"one":[F(1)],"t":[F(0),F(1)],"right":[BB,F(-1)],"both":[F(0),BB,F(-1)]}
            q=add(q,[a*x for x in mul(u,factors[typ])])
        if trim(q)!=p:raise ValueError("square certificate does not match polynomial")
    else:
        d=spec.get("bernstein_degree",len(p)-1)
        if type(d) is not int or d<len(p)-1 or d>4096:
            raise ValueError("Bernstein degree out of range")
        pp=[a*BB**j/comb(d,j) for j,a in enumerate(p)]
        for k in range(d+1):
            if sum(a*comb(k,j) for j,a in enumerate(pp[:k+1]))<0:
                raise ValueError("negative Bernstein coefficient; no certificate from this degree")
    return p


def verify(spec):
    ell=spec.get("negative_cycle_edges")
    if ell is not None and (type(ell) is not int or ell<2):
        raise ValueError("negative cycle must have >=2 edges")
    if ell is None and "angle_min" not in spec:
        raise ValueError("supply angle_min or negative_cycle_edges")
    a=F(3,ell) if ell is not None else rat(spec["angle_min"])
    if "angle_min" in spec and ell is not None and rat(spec["angle_min"])!=a:
        raise ValueError("use only one angle input")
    if not 0<a<=3:raise ValueError("angle_min must lie in (0,3]")
    B=18/a;C=72/a
    p=checked_polynomial(spec,B)
    m=list(map(rat,spec["moments_even"]))
    if len(m)<max(2,len(p)) or m[0]!=1 or not 0<m[1]<=1 or any(
        not 0<=v<=u for u,v in zip(m,m[1:])):
        raise ValueError("bad normalized even moments")
    c=[F(comb(2*k,k),4**k) for k in range(len(p))]
    q=sum((u*v/f for u,v,f in zip(p,m,c)),F(0))
    K=sum((abs(p[j])*2*j*B**(2*j-1)*C**(4*j)/c[j] for j in range(1,len(p))),F(0))
    e=min(a*a/4,F(1,4),(q/K)**2) if q<0 else F(0)
    result={"radial_moment_test_value":str(q),"dimensionless_edge_defect_lower":str(e),
            "radial_radius_bound":str(B),"positive_obstruction":q<0}
    if ell is not None:
        r=rat(spec.get("cycle_max_length",1))
        if r<=0:raise ValueError("positive cycle maximum length required")
        result["actual_total_energy_gap_lower"]=str(m[1]*e/r)
    return result


def main():
    if sys.argv[1:]==["--example"]:
        print(json.dumps({"negative_cycle_edges":3,"moments_even":[1,"8/15","13/35"],
              "polynomial":["256/225","-32/15",1],"squares":[[1,"one",["-16/15",1]]]}))
    elif len(sys.argv)==1:
        print(json.dumps(verify(json.load(sys.stdin))))
    else:raise SystemExit("usage: angular_moment_gap.py [--example]")


if __name__=="__main__":
    main()

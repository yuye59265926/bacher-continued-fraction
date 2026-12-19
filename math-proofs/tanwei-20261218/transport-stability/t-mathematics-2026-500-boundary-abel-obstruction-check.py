#!/usr/bin/env python3
"""Author replay #500: positive polynomial and exact moment/Abel controls."""
from copy import deepcopy
from fractions import Fraction as F
from itertools import product
from math import comb
from boundary_abel_obstruction import build,verify,params,I


def equations():
    count=0
    for j,s in product(range(12),range(18)):
        assert I(j,s)==sum((F(2*(-1)**k*comb(s,k),2*(j+k)+1)
                           for k in range(s+1)),F(0))
        count+=1
    vals=[F(1)]
    for s in range(1,41):vals.append(vals[-1]*F(2*s,2*s-1))
    for s in range(2,41):
        assert vals[s]-2*vals[s-1]+vals[s-2]==-vals[s-2]/((2*s-3)*(2*s-1))
    print(f"{count} exact moment integrals and 39 Abel second-difference identities")


def cases():
    count=0
    for D,m in product((7,9,11,15,21),(1,3,6)):
        out=build({"sphere_dimension":D,"half_moment_order":m})
        a=out["report"]
        assert a==verify(out["certificate"]) and a["no_radial_extension"]
        d,_,s,c,z=params(out["certificate"]["spec"])
        h=list(map(F,a["density_coefficients_y"]))
        for j in range(m+1):
            assert sum((v*I(j,k) for k,v in enumerate(h)),F(0))==c*I(j,s)
        tau=F(a["inward_abel_location"])
        v=F(1);b=F(0)
        for k,x in enumerate(h):
            if k:v*=F(2*k,2*k-1)
            b+=x*v*tau**k
        assert b==F(a["sqrt_t_times_inward_tail_derivative"])<0
        for i in range(1,20):
            y=F(i,20)
            assert sum(x*y**k for k,x in enumerate(h))>0
        count+=1
    r=build({"sphere_dimension":7,"half_moment_order":3})
    for key,x in (("delta","1/2"),("repair_coefficients",["0"]*4)):
        bad=deepcopy(r["certificate"]);bad[key]=x
        try:verify(bad)
        except ValueError:pass
        else:raise AssertionError("malformed proof accepted")
    print(f"{count} exact polynomial examples, all moments and Abel signs recomputed, 285 positive samples, two altered rejects")


if __name__=="__main__":
    equations()
    cases()

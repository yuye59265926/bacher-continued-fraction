#!/usr/bin/env python3
"""Author replay #499: exact multiscale sums and certificate validation."""
from copy import deepcopy
from fractions import Fraction as F
from itertools import product
from critical_abel_layers import build, bump_moment, sum_moment, verify


def finite_enumeration():
    total=0
    for A,s,J,j in product((F(1,8),F(1,3),F(2)),range(2,7),range(1,8),range(9)):
        a=F(1,4)
        direct=F(0)
        for k in range(J):
            r=F(1,4**(k+s))
            direct+=A*F(1,2**(k+s))*bump_moment(a+r,a+2*r,j)
        assert sum_moment(A,s,J,j)==direct
        total+=1
    print(f"{total} exact geometric moments vs direct layer enumeration")


def certs():
    count=0
    for D,m,A in product((3,5,9),(1,3,5),(F(1,4),)):
        out=build({"sphere_dimension":D,"half_moment_order":m,"amplitude":str(A)})
        c=out["certificate"];r=out["report"]
        assert verify(c)==r and r["matched_degree"]==2*m
        assert F(r["abel_increase_lower"])>0 and F(r["critical_holder_norm_upper"])==3*A
        count+=1
    base=build({"sphere_dimension":3,"half_moment_order":3,"amplitude":"1/4"})
    assert base["certificate"]["layers"]==257
    for key,f in (("layers",lambda x:x-1),("compensation",lambda x:["0"]*len(x)),
                  ("scale_exponent",lambda x:1)):
        d=deepcopy(base["certificate"]);d[key]=f(d[key])
        try: verify(d)
        except ValueError: pass
        else: raise AssertionError("invalid certificate accepted")
    print(f"{count} exact density/moment/Abel certificates, critical 257-layer example and three altered rejects")


if __name__=="__main__":
    finite_enumeration()
    certs()

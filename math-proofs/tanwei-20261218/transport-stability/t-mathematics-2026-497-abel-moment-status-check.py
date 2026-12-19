#!/usr/bin/env python3
"""Author replay #497, independent exact polynomial and Abel checks."""
from copy import deepcopy
from fractions import Fraction as F
from itertools import product
from math import comb,isqrt
from abel_moment_obstruction import bm, build, unpack, verify


def polynomial_integral(a,b,P,j):
    c=[F(0)]*(2*P+1)
    for i,k in product(range(P+1),repeat=2):
        c[i+k]+=comb(P,i)*comb(P,k)*(-a)**(P-i)*(-1)**k*b**(P-k)
    return sum((x*(b**(2*j+k+1)-a**(2*j+k+1))/(2*j+k+1) for k,x in enumerate(c)),F(0))/(b-a)**(2*P)


def primitives():
    n=0
    for a,h,p,j in product((F(0),F(1,17),F(1,4),F(3,7)),(F(1,12),F(1,7),F(1,3)),range(6),range(8)):
        b=a+h
        assert bm(a,b,p,j)==polynomial_integral(a,b,p,j)
        n+=1
    for D in range(3,28,2):
        _,_,_,_,s,C,_,_=unpack({"sphere_dimension":D})
        g=[(-1)**i*comb(s,i) for i in range(s+1)]
        assert C*sum(F(2*c,2*i+1) for i,c in enumerate(g))==1
        assert C*sum(F(2*c,2*i+3) for i,c in enumerate(g))==F(1,D)
    print(f"{n} exact Bernstein integral expansions, 13 baseline mass/variance controls")


def roots(x):
    Q=10**34
    t=x*Q*Q
    k=isqrt(t.numerator//t.denominator)
    return F(k,Q),F(k+1,Q)


def full_certificates():
    count=0
    for D,m,p in product((3,5,9,15),(1,3,6),(0,1,3)):
        z=build({"sphere_dimension":D,"half_moment_order":m,"bump_power":p})
        assert verify(z["certificate"])==z["report"]
        assert z["report"]["matched_degree"]==2*m
        assert F(z["report"]["abel_increase_lower_rounded"])>0
        assert z["report"]["variance"]==str(F(1,D))
        count+=1
    z=build({"sphere_dimension":3,"half_moment_order":4,"bump_power":0})
    c=z["certificate"]; d=F(c["delta"]); a=F(1,4); b=a-d; A=F(1,10)
    # For step P=0 and uniform baseline, the actual tail difference is
    # elementary. The repairing supports are all below b.
    direct=(roots(1-a*a)[0]-roots(1-b*b)[1]+2*A*(
       roots((a+d)**2-a*a)[0]-roots((a+d)**2-b*b)[1]+roots(a*a-b*b)[0]))
    assert direct>F(z["report"]["abel_increase_lower_rounded"])>0
    for key,val in (("delta","1/16"),("compensation",["0"]*5)):
        q=deepcopy(c);q[key]=val
        try: verify(q)
        except ValueError:pass
        else:raise AssertionError("altered certificate accepted")
    print(f"{count} moment-preserving positive-density certificates; elementary actual Abel gap control; 2 tampered rejects")


if __name__=="__main__":
    primitives()
    full_certificates()

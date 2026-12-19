#!/usr/bin/env python3
"""Author replay #498; exact witness checks and interpolation constants."""
from fractions import Fraction as F
from math import comb,factorial
from angular_moment_gap import checked_polynomial,verify


def witness():
    data={"negative_cycle_edges":3,"moments_even":[1,"8/15","13/35"],
          "polynomial":["256/225","-32/15",1],"squares":[[1,"one",["-16/15",1]]]}
    a=verify(data)
    q=F(104,105)-F(256,225)
    assert a["positive_obstruction"] and F(a["radial_moment_test_value"])==q
    assert F(a["dimensionless_edge_defect_lower"])>0
    assert F(a["actual_total_energy_gap_lower"])==F(8,15)*F(a["dimensionless_edge_defect_lower"])
    b=verify(dict(data,cycle_max_length=2))
    assert 2*F(b["actual_total_energy_gap_lower"])==F(a["actual_total_energy_gap_lower"])
    a2=verify(dict(data,moments_even=[1,"1/3","1/5"]))
    assert not a2["positive_obstruction"] and a2["dimensionless_edge_defect_lower"]=="0"
    for bad in (dict(data,squares=[[1,"one",["-15/16",1]]]),
                dict(data,negative_cycle_edges=1),dict(data,moments_even=[1,"9/2","1/5"])):
        try:verify(bad)
        except ValueError:pass
        else:raise AssertionError("invalid input accepted")
    print("strict moment witness for a positive density; uniform control; exact length scaling; three bad inputs rejected")


def algebra():
    count=0
    BB=F(18)**2
    # p=t(B^2-t), a Bernstein polynomial at all degrees >=2.
    p=[F(0),BB,-F(1)]
    for d in range(2,61):
        assert checked_polynomial({"polynomial":p,"bernstein_degree":d},F(18))==p
        for k in range(d+1):
            c=sum(p[j]*BB**j*F(comb(k,j),comb(d,j)) for j in range(min(2,k)+1))
            assert c==BB**2*F(k*(d-k),d*(d-1))
            count+=1
    for r in range(1,30):
        # Algebra of the Lagrange-node factorial sum.
        assert sum((F(1,factorial(j)*factorial(2*r-j)) for j in range(2*r+1)),F(0))==F(2**(2*r),factorial(2*r))
    for r in range(1,80):
        # Coordinate moment of a uniform circle.
        assert F(comb(2*r,r),4**r)/F(comb(2*r-2,r-1),4**(r-1))==F(2*r-1,2*r)
    print(f"{count} exact interval-Bernstein identities; 29 interpolation and 79 angular-moment recurrences")


if __name__=="__main__":
    witness()
    algebra()

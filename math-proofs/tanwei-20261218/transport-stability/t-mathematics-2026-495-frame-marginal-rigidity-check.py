#!/usr/bin/env python3
"""Author replay #495, exact rational finite-dimensional controls."""
from fractions import Fraction as F
from itertools import product
from frame_marginal_rigidity import verify, sphere_moments


def thresholds():
    count=0
    for d in range(2,35):
        kappa=F(3*d,d+2)
        a=verify({"mode":"negative_clique","n":d+1,"kurtosis":kappa})
        b=verify({"mode":"negative_clique","n":d+2,"kurtosis":kappa})
        c=verify({"mode":"doubled_clique","n":d,"kurtosis":kappa})
        e=verify({"mode":"doubled_clique","n":d+1,"kurtosis":kappa})
        assert a["status"]==c["status"]=="boundary_moment_rigidity"
        assert b["status"]==e["status"]=="strict_kurtosis_obstruction"
        assert a["gram_rank"]==c["gram_rank"]==d
        assert F(a["necessary_kurtosis"])==F(c["necessary_kurtosis"])==kappa
        assert a["W1_over_std_upper_if_angular_equality"]=="0"
        count+=4
    print(f"{count} exact negative/doubled-clique dimension boundaries")


def moments():
    count=0
    for d in [F(1),F(2),F(3),F(4),F(8),F(15),F(27,11)]:
        a=sphere_moments(d,20)
        assert a[1]==1 and a[2]==3*d/(d+2)
        for k in range(20):
            assert a[k+1]*(2*k+d)==d*(2*k+1)*a[k]
            count+=1
    # Independent normalized moments for uniform on [-sqrt(3),sqrt(3)]
    assert sphere_moments(F(3),8)==[F(3**k,2*k+1) for k in range(9)]
    # Sphere frame moment identity, per incl. fractional leverage variables.
    q=0
    for a,b,k in product(range(1,10),range(2,10),range(0,11)):
        f=F(a,a+b)
        lhs=f+(1-f)/F(2*k+1)
        assert lhs==F(1+2*k*f,2*k+1)
        q+=1
    print(f"{count} even-moment recurrence checks; {q} leverage normalization identities")


def structure():
    equi=[[1 if i==j else "1/3" for i in range(3)] for j in range(3)]
    a=verify({"gram":equi,"kurtosis":"81/49"})
    assert a["effective_dimension"]=="27/11" and a["gram_rank"]==3
    assert not a["tight_on_full_span"] and a["status"]=="boundary_moment_rigidity"
    A=verify({"mode":"doubled_clique","n":3,"weights":["1/2","1/3","1/6"],"kurtosis":"27/16"})
    assert A["status"]=="boundary_leverage_obstruction"
    T=verify({"gram":[[1,1,0],[1,1,0],[0,0,1]],"weights":["1/4","1/4","1/2"],"kurtosis":"8/5"})
    assert T["tight_on_full_span"] and T["gram_rank"]==2
    assert F(T["W1_over_std_upper_if_angular_equality"])**2>=F(40,3)
    for bad in ({"gram":[[1,2],[2,1]]},{"gram":[[1,0],[0,1]],"weights":[1,1]},
                {"mode":"negative_clique","n":1}):
        try:verify(bad)
        except ValueError:pass
        else:raise AssertionError("bad input accepted")
    print("noninteger effective dimension, uneven leverage obstruction and repeated-vector tight frame checked; 3 rejects")


if __name__=="__main__":
    thresholds()
    moments()
    structure()

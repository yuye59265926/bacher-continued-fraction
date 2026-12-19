#!/usr/bin/env python3
"""Author replay #494. Exact rational comparisons and sample controls."""
from fractions import Fraction as F
from itertools import product
from hankel_energy_gap import law_model, verify


def examples():
    d={"law":{"kind":"arcsine_sum","radii":["1/2","1/2"]},
       "nodes":[0,"13/2"],"coefficients":["-2/5",1]}
    a=verify(d)
    assert a["negative_witness"] and F(a["kernel_quad_upper"])<F("-.04625")
    assert F(a["kinetic_excess_lower"])>F(".0011042")
    assert a["finite_clique_saturation_excluded_from_n"]==71
    phi,var,known=law_model(d["law"],60)
    # The entire characteristic function is nonnegative by the convolution
    # formula, not merely on these points.
    assert var==F(1,4) and not known
    for k in range(21): assert phi(F(k*k,4))[1]>=0
    for law in ({"kind":"gaussian_mixture","terms":[[1,"1/2"],[4,"1/2"]]},
                {"kind":"laplace","radius":"1/2"}):
        a=verify(dict(d,law=law))
        assert not a["negative_witness"] and a["gaussian_mixture_by_input"]
        assert F(a["kinetic_excess_lower"])==0
    ar=verify({"law":{"kind":"arcsine"},"nodes":[0,"63/10"],
               "coefficients":["1/20",1]})
    assert ar["negative_witness"] and F(ar["arc_circle_per_edge_lower"])>F(".16111")
    assert ar["finite_clique_saturation_excluded_from_n"]==17
    for bad in (dict(d,nodes=[0,-1]),dict(d,order=1,nodes=[0,100]),dict(d,coefficients=[]),
                dict(d,law={"kind":"gaussian_mixture","terms":[[1,"1/3"]]})):
        try:verify(bad)
        except ValueError:pass
        else:raise AssertionError("invalid input accepted")
    print("two Gaussian-mixture positive controls; arcsine and arcsine-convolution obstructions; four invalid inputs rejected")


def gaussian_gram():
    law={"kind":"gaussian_mixture","terms":[["3/2",1]]}
    phi,_,_=law_model(law,32)
    nodes=(F(0),F(1,8),F(2),F(7),F(18))
    count=0
    for a,b in product(nodes,repeat=2):
        lo,hi=phi(a+b)
        l,L=phi(a)
        q,Q=phi(b)
        assert lo<=L*Q and l*q<=hi
        count+=1
    for c in product(range(-1,2),repeat=3):
        out=verify({"law":law,"nodes":[0,2,7],"coefficients":list(c)})
        assert not out["negative_witness"]
        count+=1
    # Finite simplex angle algebra without trig: two nonnegative direction
    # coefficients with squared normalized length a^2+b^2+2ab/(n-1).
    k=0
    for n,r,s in product(range(3,15),range(0,5),range(0,5)):
        if not r+s:continue
        v=F(1,n-1)
        a=F(r*r+s*s)+2*v*r*s
        old=F((r-s)**2)
        m=F(r*r+s*s)
        assert F(n-1,n)*(a-m)==F(1,n)*(m-old)
        k+=1
    print(f"{count} Gaussian Hankel identities/positivity witnesses and {k} finite cosine-normalization identities")


if __name__=="__main__":
    examples()
    gaussian_gram()

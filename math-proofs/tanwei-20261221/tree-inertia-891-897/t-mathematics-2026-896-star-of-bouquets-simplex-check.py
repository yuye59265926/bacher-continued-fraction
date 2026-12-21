"""TV #896 author check, stdlib; sibling A419 only."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import runpy

A419=runpy.run_path(str(Path(__file__).with_name(
    "t-tool-2026-star-of-bouquets-simplex.py")))
T=A419["trial"]


def tangent_examples():
    samples=0
    for A,k in product((Q(101,100),Q(11,10),Q(4,3),Q(7,4),Q(199,100)),range(3,9)):
        s=Q(1,k)
        N=lambda h:A-h+2*(1-h)*(h-s)
        F=lambda h:h*(A-h)/N(h)
        for x,y in product((Q(0),Q(1,16),Q(1,8),Q(1,3),Q(1,2)),
                           (Q(0),s/2,s)):
            M=(2*A-1-2*s)*y*y-2*(A-2*s)*y+A*(A-2*s)
            left=N(x)*N(y)**2*(F(y)+(x-y)*M/N(y)**2-F(x))
            B0=2*(A-2*s)*(A*(1+s-2*y)-s+y*y)
            z=y/s
            B1=((A-2*s)*(2*A*s+A-2*s)*(1-z)**2
               +2*(A-s)*(A-2*s)*z*(1-z)+(1-2*s)*(A-s)**2*z*z)
            assert left==(x-y)**2*((1-2*x)*B0+2*x*B1)
            assert left>0 or x==y
            samples+=1
        for x in (Q(51,100),Q(2,3),Q(9,10),Q(1)):
            y=s*(1-x)/(1-s)
            left=(1-F(x)-(1/s-1)*F(y))*N(x)*N(y)*(1-s)**2
            assert left==2*(x-s)**2*(1-2*s)*(1-x)*(A+s*x-2*s)
            assert left>0 or x==1
            samples+=1
    return samples


def spectral_profiles():
    outcomes=[]
    for n,k,lo,hi in ((2,3,Q(87,50),Q(177,100)),
                       (4,4,Q(21,10),Q(107,50)),
                       (8,5,Q(57,25),Q(58,25))):
        ns=(n,)*k
        r=T(ns,lo,96); R=T(ns,hi,96)
        assert r["lower"]>1 and R["upper"]<1, (n,k,r,R)
        outcomes.append((n,k))
    return outcomes


def main():
    a=tangent_examples()
    p=spectral_profiles()
    ns=(2,3,5)
    lo,hi=Q(241,125),Q(387,200)
    r,R=T(ns,lo,192,test_faces=True),T(ns,hi,192)
    assert r["lower"]>1 and R["upper"]<1
    assert max(r["zero_upper"])<1 and max(r["half_upper"])<1
    assert r["lower_grid"] in [(56,65,71),(55,65,72),(56,64,72)]
    print("heterogeneous rational bracket:",lo,hi,
          "sum lower/upper",r["lower"],R["upper"])
    print("face and dominance upper:",r["zero_upper"],r["half_upper"])
    phi,C=A419["formal_homogeneous_arms"](
        ns,(Q(59,100),Q(66,100),Q(3,4)),(Q(3,10),Q(8,25),Q(7,20)),
        (Q(1,2),Q(31,50),Q(4,5)),(Q(69,100),Q(18,25),Q(7,10)))
    assert phi>lo and A419["euclidean_squared_distances"](C)
    print("exact Euclidean lower ratio:",phi,"~",float(phi))
    _,Cbad=A419["formal_homogeneous_arms"](
        (2,2,2),(1,10,10),(Q(1,10),)*3,(1,)*3,(1,)*3)
    assert Cbad[0][1]==Cbad[0][2] and Cbad[1][2]>4*Cbad[0][1]>0
    assert not A419["euclidean_squared_distances"](Cbad)
    assert A419["euclidean_squared_distances"](((0,0,1),(0,0,1),(1,1,0)))
    print("PASS #896:",a,"exact rational compression identities,",
          len(p),"uniform grid brackets, 1 heterogeneous bracket,",
          "6 strict faces/regions, 1 saturated rational stress, 1 CND negative.")


if __name__=="__main__":
    main()

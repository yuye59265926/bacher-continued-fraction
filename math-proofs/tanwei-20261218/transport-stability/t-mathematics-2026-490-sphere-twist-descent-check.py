#!/usr/bin/env python3
"""Author replay #490, exact outward bounds only."""
from fractions import Fraction as F
from math import factorial, prod
from sphere_twist_energy import (BDEF, angle_square, example, moment, pi_bounds,
                                 twist_integrals, verify)


def numeric_certificates():
    p,P=pi_bounds()
    assert F(314159265358979323846,10**20)<p<P<F(314159265358979323847,10**20)
    aq,AQ=angle_square(F(1,3))
    assert F(12309,10000)**2<aq<AQ<F(1231,1000)**2
    d=verify(example())
    lo,hi=(6*F(d["trial_formula_"+s]) for s in ("lower","upper"))
    assert F("0.60669445")<lo<hi<F("0.60669447")
    k,K,j,J=twist_integrals(F(0))
    assert k<(p*p+3)/24<(P*P+3)/24<K
    assert F("0.02897828")<j<J<F("0.02897829")
    baseline=(p*p+3)*aq/32
    assert baseline-hi>F("0.0027058")
    d2=verify(dict(example(),length="5/2"))
    assert abs(F(d2["trial_formula_upper"])*F(5,2)-F(d["trial_formula_upper"]))<F(1,10**14)
    s,S,_,_=twist_integrals(F(1))
    tau,TAU=(p*p-4)/2,(P*P-4)/2
    avg_lo=6*(tau*s+j/3)/(P*P)
    avg_hi=6*(TAU*S+J/3)/(p*p)
    assert F("0.94911")<avg_lo<avg_hi<F("0.949112")
    print(f"tetra trial interval ({float(lo):.12f}, {float(hi):.12f}); guaranteed improvement > .0027058")
    print(f"asymptotic clique ratio trial in ({float(avg_lo):.10f}, {float(avg_hi):.10f})")
    eps=F(1,10000)
    ss,SS,_,_=twist_integrals(eps)
    d0=-prod(BDEF)*(15-p*p)/(12*p*p)
    d1=-prod(BDEF)*(15-P*P)/(12*P*P)
    assert d0-F(1,10**5)<(ss-K)/eps<=(SS-k)/eps<d1+F(1,10**5)
    print("one-sided exact secant enclosure agrees with analytic derivative")
    for bad in (dict(example(),axis=[1,1,0]),dict(example(),cosine="4/3"),
                dict(example(),epsilon="5/3"),dict(example(),length=0)):
        try: verify(bad)
        except ValueError: pass
        else: raise AssertionError("invalid input accepted")


def moment_checks():
    n=0
    for i in range(0,12,2):
        for j in range(0,12,2):
            for k in range(0,12,2):
                a,b=moment(i,j,k)
                arr=[moment(i+2,j,k),moment(i,j+2,k),moment(i,j,k+2)]
                assert a<=sum(x[1] for x in arr) and sum(x[0] for x in arr)<=b
                assert 0<=a<=b
                n+=1
    for xyz in ((1,0,0),(0,1,0),(0,0,1),(3,7,9)):
        assert moment(*xyz)==(0,0)
    p,P=pi_bounds()
    assert twist_integrals(F(0),axis=(1,0,0))[2:]==(0,0)
    print(f"{n} sphere-moment recursion checks, 4 exact odd zeros, axial zero control, 4 malformed inputs rejected")


if __name__=="__main__":
    numeric_certificates()
    moment_checks()

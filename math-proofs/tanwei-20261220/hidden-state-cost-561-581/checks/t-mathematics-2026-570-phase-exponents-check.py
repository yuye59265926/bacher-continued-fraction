"""Author replay #570/A93, Python standard library."""
from fractions import Fraction as F
from math import gcd,log
from random import Random
from contextlib import redirect_stdout
import io
import json
import sys
from cf_clock import (gap_certificate, forecast, clock_bounds, power_prefix,
                      phase_interval, convergents, _cli)


def dist(x):
    r=x-x.numerator//x.denominator
    return min(r,1-r)


def brute_G(a,Q):
    return min(dist(q*a)/(q*q) for q in range(1,Q+1))


def brute_F(a,eta,cap):
    return next(q for q in range(1,cap+1) if dist(q*a)<=eta*q*q)


def windows():
    rng=Random(11570);tested=0
    for q in range(2,18):
        for _ in range(6):
            p=rng.randrange(1,q)
            if gcd(p,q)!=1:continue
            Q=q+rng.randrange(0,80)
            d=F(rng.randint(1,15),50*Q)
            a=F(p,q)+rng.choice([-1,1])*d/q
            r=gap_certificate(a,a,p,q,Q)
            assert r["denominator"]==q*(Q//q)
            assert r["lower"]==r["upper"]==brute_G(a,Q)
            tested+=1
    try:gap_certificate("3/10","9/10",1,2,100)
    except ValueError:pass
    else:raise AssertionError("uncertified gap accepted")
    return tested


def forecasts():
    rng=Random(51570);n=0
    for _ in range(40):
        prefix=[0]+[rng.randrange(1,10) for _ in range(7)]
        l,h=phase_interval(prefix)
        a=(l+h)/2
        for eta in [F(1,10),F(1,90),F(1,1000),F(1,10000)]:
            B=forecast(prefix,eta)
            true=brute_F(a,eta,B["upper"])
            assert B["lower"]<=true<=B["upper"]
            n+=1
    return n


def large_gap_and_cli():
    prefix=power_prefix(9,1)
    C=convergents(prefix)
    p,q=C[-3];qn=C[-2][1]
    l,h=phase_interval(prefix)
    Q=qn//3
    assert Q>=10**11
    cert=gap_certificate(l,h,p,q,Q)
    assert cert["lower"]>0 and cert["denominator"]<=Q
    # A conjugate useful asymptotic ratio, not a numerical proof of the limit.
    exponent=log(cert["lower"].denominator/cert["lower"].numerator)/log(Q)
    assert 2.49<exponent<2.60
    prev=sys.stdin
    try:
        x={"partials":prefix,"eta":"1/1000000000000"}
        sys.stdin=io.StringIO(json.dumps(x));s=io.StringIO()
        with redirect_stdout(s):_cli()
        r=json.loads(s.getvalue())
        assert r["lower"]<=r["positive_upper"]
        assert r["polygon_vertices"]%2==0
    finally:sys.stdin=prev
    return Q,cert["denominator"],exponent


if __name__=="__main__":
    print("PASSED #570/A93:",windows(),"exact gap scans;",forecasts(),"inverse denominator checks.")
    print("Large gap (Q,winning denominator, finite exponent):",large_gap_and_cli())

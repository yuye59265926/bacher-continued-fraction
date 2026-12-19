#!/usr/bin/env python3
"""Author replay for #489. Exact rational inequalities, no float decisions."""
from copy import deepcopy
from fractions import Fraction as F
from itertools import product
from math import factorial
from sphere_quantile_energy import acos2_bounds, pi_bounds, psd_rank, tetrahedron, verify


def cos_interval(x,n=8):
    p=sum(((-1)**k*x**(2*k)/factorial(2*k) for k in range(n)),F(0))
    q=p+(-1)**n*x**(2*n)/factorial(2*n)
    return min(p,q),max(p,q)


def complete_family():
    p,P=pi_bounds()
    q,Q=F(12309,10000),F(1231,1000)
    assert cos_interval(q)[0]>F(1,3)>cos_interval(Q)[1]
    t,T=(p*p-4)/2,(P*P-4)/2
    r,R=(p*p+3)/12,(P*P+3)/12
    h=12*(Q*Q+(P-q)**2)
    upper={0:F(0),1:F(0),2:F(0),3:P*P/3,4:6*Q*Q,5:11*P*P/6,
           6:3*P*P,7:F(9,2)*P*P,8:h}
    lower_A=p*p/6-R*T/2
    c8lo=28*t-h
    assert c8lo>0
    lower_B=-P*P/2+r*t/2+r*c8lo/8
    assert lower_A>F(7,100) and lower_B>F(-2,3)
    margin=lambda n,upper_sum: p*p*(n-1)*(n-2)/6-R*upper_sum
    slacks=[margin(n,upper[n]) for n in range(4,8)]
    slacks.extend(margin(8+k,h+upper[k]+8*k*T) for k in range(8))
    assert min(slacks)>F(11,100)
    assert F(95671877,10**8)<r*3*t/(P*P)<R*3*T/(p*p)<F(95671878,10**8)
    aa,bb=acos2_bounds(F(1,3),32)
    assert q*q<aa<=bb<Q*Q
    print(f"all-family exact: 12 base slacks; min>{float(min(slacks)):.7f}; quadratic A>{float(lower_A):.7f}, B>{float(lower_B):.7f}")
    print("rank-three n->infty ratio is in the proved rational interval (0.95671877, 0.95671878)")


def psd_and_formula():
    s=tetrahedron(32)
    cert=verify(s)
    a,b=F(cert["formula_lower"]),F(cert["formula_upper"])
    p,P=pi_bounds()
    assert cert["gram_rank"]==3
    assert 0<b-a<F(1,10**16)
    assert b<p*p/16-F(7,1000)
    assert psd_rank([[1,1],[1,1]])==1
    assert verify({"gram":[[1,-1],[-1,1]],"ambient":2,"edges":[[0,1,-1,1]]})["formula_upper"]=="0"
    bad=deepcopy(s)
    bad["ambient"]=2
    bad2={"gram":[[1,1,1],[1,1,-1],[1,-1,1]],"edges":[]}
    for t in (bad,bad2):
        try: verify(t)
        except ValueError: pass
        else: raise AssertionError("bad rank/PSD accepted")
    print(f"tetrahedron interval width {float(b-a):.3g}; formula upper {float(b):.12f}; strict over-planar gap >0.007")


def moving_pins():
    count=0
    mu=F(3,2) # common symbolic factor; algebra works for every positive mu
    for ratio in (F(1,9),F(1,3),F(2,3),F(1),F(3,2),F(4),F(10)):
        c,d=mu*ratio,mu/ratio
        for a,b,x,y in product(range(-2,3),repeat=4):
            e=c*(a*a+x*x)+d*(b*b+y*y)+2*mu*(b*x+a*y)+(a+x)**2+(b+y)**2
            sos=mu/ratio*((ratio*x+b)**2+(ratio*a+y)**2)+(a+x)**2+(b+y)**2
            assert e==sos>=0
            if not e: assert x==-a and y==-b and b==ratio*a
            count+=1
        a,b,x,y=1,ratio,-1,-ratio
        assert c*(a*a+x*x)+d*(b*b+y*y)+2*mu*(b*x+a*y)==0
    assert 8-4*pi_bounds()[0]<0
    print(f"pinned Hessian: {count} exact square decompositions; 7 phase nulls; exact negative moment-only control")


if __name__=="__main__":
    complete_family()
    psd_and_formula()
    moving_pins()

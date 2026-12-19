#!/usr/bin/env python3
"""Author replay #496: exact bump polynomial, moment cancellation, and certificates."""
from copy import deepcopy
from fractions import Fraction as F
from itertools import product
from math import prod
from marginal_projection_counter import build, templates, verify


def mult(A,B):
    out={}
    for a,x in A.items():
        for b,y in B.items():
            t=tuple(i+j for i,j in zip(a,b))
            out[t]=out.get(t,0)+x*y
    return {a:x for a,x in out.items() if x}


def power(P,k):
    Q={(0,0,0):1}
    for _ in range(k):Q=mult(Q,P)
    return Q


def deriv(P,v):
    Q={}
    for a,x in P.items():
        for j,k in enumerate(a):
            if k and v[j]:
                b=a[:j]+(k-1,)+a[j+1:]
                Q[b]=Q.get(b,0)+k*x*v[j]
    return {a:x for a,x in Q.items() if x}


def ball_moment(a):
    if any(x%2 for x in a):return F(0)
    n=sum(a)//2
    return F(prod(prod(range(1,k,2)) for k in a),prod(3+2*k for k in range(1,n+1)))


def test_polynomial():
    spec={"mode":"normals","normals":[[0,0,1],[0,1,0]],"moment_order":2}
    m,d,v,u,hpow,g0,G,B,a,I=templates(spec)
    H=power({(0,0,0):1,(2,0,0):-1,(0,2,0):-1,(0,0,2):-1},hpow)
    P=power({(1,0,0):u[0],(0,1,0):u[1],(0,0,1):u[2]},2*len(v))
    g=mult(H,P)
    for r in v:g=deriv(deriv(g,r),r)
    assert g[(0,0,0)]==g0
    assert sum(map(abs,g.values()))<=G
    def moment(b):return sum((c*ball_moment(tuple(i+j for i,j in zip(a,b))) for a,c in g.items()),F(0))
    count=0
    for b in product(range(2*len(v)),repeat=3):
        if sum(b)>=2*len(v):continue
        assert moment(b)==0
        count+=1
    plane=0
    for i,j in product(range(10),repeat=2):
        for b in ((i,j,0),(i,0,j)):
            assert moment(b)==0
            plane+=1
    r=F(build(spec)["certificate"]["epsilon"])
    for y in product((-r/2,F(0),r/2),repeat=3):
        assert sum((c*prod(q**k for q,k in zip(y,b)) for b,c in g.items()),F(0))>=g0/2
    print(f"{count} low full moments, {plane} projected moments, 27 inner bump tests exact")


def certificates():
    count=0
    for n in (4,5,6,8):
        for m in (1,2,3,6):
            out=build({"mode":"simplex","n":n,"moment_order":m})
            r=out["report"]
            assert verify(out["certificate"])==r
            assert r["dimension"]==n-1 and r["moments_match_through_degree"]==2*m
            assert r["even_derivative_order"]>=2*(m+1)
            assert F(r["core_negative_radial_level"])<0
            count+=1
    a=build({"mode":"simplex","n":4,"moment_order":3,"baseline_factor":10000})
    assert F(a["report"]["actual_unit_ball_total_variation_upper"])<F(51,1000000)
    for field,x in (("epsilon","1/2"),("annular_corrections",["0"]*4)):
        z=deepcopy(a["certificate"]);z[field]=x
        try: verify(z)
        except ValueError: pass
        else:raise AssertionError("altered certificate accepted")
    print(f"{count} simplex moment-annulus certificates; close-to-radial positive law; two tampered certificates rejected")


if __name__=="__main__":
    test_polynomial()
    certificates()

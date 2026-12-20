"""Author replay for #678; place this file next to A201 under its original name."""
from fractions import Fraction as F
from itertools import permutations
from math import factorial,sqrt,isclose
from pathlib import Path
from random import Random
import importlib.util
import sys
if "_a201" not in sys.modules:
    spec=importlib.util.spec_from_file_location("_a201",Path(__file__).with_name(
        "t-tool-2026-rotating-rank-one-leaf-law.py"))
    mod=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    sys.modules["_a201"]=mod
A=sys.modules["_a201"]

def det(a):
    n=len(a)
    out=F(0)
    for s in permutations(range(n)):
        p=F((-1)**sum(s[i]>s[j] for i in range(n) for j in range(i+1,n)))
        for i in range(n):
            p*=a[i][s[i]]
        out+=p
    return out

def coeff(repeated,slots):
    d=len(repeated)
    ans=F(0)
    for c in permutations(range(d),len(slots)):
        M=[row[:] for row in repeated]
        for k,j in enumerate(c):
            for i in range(d):
                M[i][j]=slots[k][i][j]
        ans+=det(M)
    return ans

def rank_one(a):
    return [[x*y for y in a] for x in a]

rng=Random(678)
ct=0
for n in (2,3,4,5):
    I=[[int(i==j) for j in range(n)] for i in range(n)]
    for r in range(1,n):
        for case in range(8):
            V=[[rng.randint(-2,2) for _ in range(n)] for _ in range(r)]
            slots=[rank_one(a) for a in V]
            if case%2:
                slots=[[[x+y for x,y in zip(a,b)] for a,b in zip(H,
                      rank_one([rng.randint(-1,1) for _ in range(n)]))] for H in slots]
            assert A.psd_transverse_coefficient(*slots)==coeff(I,slots)
            base=[rank_one([rng.randint(-2,2) for _ in range(n)]) for j in range(n-r)]
            # Completely different coefficient via direct column selection.
            zero=[[0]*n for _ in range(n)]
            exact=coeff(zero,base+slots)
            comparator=coeff(I,base)*factorial(r)  # treating each I as distinct
            assert 0<=factorial(r)*exact<=A.psd_transverse_coefficient(*slots)*comparator
            ct+=1

# Sharp case: ordinary e1,e2 and transverse e3,e4.
vecs=[[int(i==j) for i in range(4)] for j in range(4)]
E=A.psd_transverse_coefficient(*[rank_one(v) for v in vecs[2:]])
I=[[int(i==j) for j in range(4)] for i in range(4)]
zero=[[0]*4 for _ in range(4)]
assert E==1
assert coeff(zero,[rank_one(v) for v in vecs])==coeff(I,[rank_one(v) for v in vecs[:2]])==1

# Smooth overlapping model: recover actual 4-color coefficient using a
# rationally rescaled Euclidean Hessian (the removed denominators R_i^3).
for x in (F(1,5),F(1),F(4,3)):
    for y in (F(-1,2),F(0),F(1,2),F(3)):
        for z in (F(1,2),F(3,2)):
            q1=rank_one((0,0,0,1))
            q2=[[int(i==j and i<3) for j in range(4)] for i in range(4)]
            B1=rank_one((y,-x,0,0))
            B2=rank_one((0,-z,y,0))
            numerator=coeff(zero,[q1,q2,B1,B2])
            assert numerator==y*y*(x*x+y*y+z*z)
            expect=float(numerator)/(24*float(x*x+y*y)**1.5*float(y*y+z*z)**1.5)
            assert isclose(A.smooth_overlap_density(float(x),float(y),float(z)),expect,
                           abs_tol=1e-15,rel_tol=1e-13)
            # Ambient hinge tangent colors remove the y direction twice
            # in the two transverse slot projections.
            assert coeff(zero,[q1,rank_one((0,1,0,0)),B1,B2])==y**4

# Cross-ratio forbids separable choices of individual leaf weights.
assert A.leaf_weight_squared(1,1)*A.leaf_weight_squared(2,2)==27
assert A.leaf_weight_squared(1,2)*A.leaf_weight_squared(2,1)==36

# True hinge mass and the b^4 constant; compare regularizations
# by integrating the direct smooth density in y after dq=f_eps'' dy.
assert isclose(A.true_hinge_rect_mass(0.001)/0.001**4,3/256,rel_tol=2e-6)
N=20000
def regularized(b,eps):
    tot=0.
    for j in range(N):
        q=-1+2*(j+0.5)/N
        y=b+eps*q/sqrt(1-q*q)
        delta=2/sqrt(4+y*y)-1/sqrt(1+y*y)
        tot+=delta*delta
    return tot*2/(24*N)
for b in (0.,1.):
    exact=A.true_hinge_rect_mass(b)
    errors=[abs(regularized(b,e)-exact) for e in (.03,.01,.003)]
    assert errors[2]<errors[1]<errors[0]
    assert errors[-1]<2e-6

print(f"#678: {ct} exact arbitrary/rank-one PSD coefficient/bound controls,")
print("24 rational geometric slots, 2 genuine-hinge regularizations, nonproduct and sharp coefficient pass")

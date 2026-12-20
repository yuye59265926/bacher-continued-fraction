"""Author replay #679, stdlib; companion A202 under the original filename."""
from fractions import Fraction as F
from itertools import product
from math import isclose,sqrt,pi
from pathlib import Path
from random import Random
import importlib.util
import sys
if "_a202" not in sys.modules:
    spec=importlib.util.spec_from_file_location("_a202",Path(__file__).with_name(
        "t-tool-2026-true-cusp-joint-slope-atoms.py"))
    mod=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    sys.modules["_a202"]=mod
A=sys.modules["_a202"]

def det(a,b,c):
    return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])

def hull_area(L):
    pts=sorted(set(L))
    up=[]; dn=[]
    for pts0,out in ((pts,up),(pts[::-1],dn)):
        for p in pts0:
            while len(out)>1 and det(out[-2],out[-1],p)<=0:
                out.pop()
            out.append(p)
    hull=up[:-1]+dn[:-1]
    if len(hull)<3:
        return F(0)
    return abs(F(sum(a[0]*b[1]-a[1]*b[0] for a,b in zip(hull,hull[1:]+hull[:1])),2))

def vertices(G):
    # Independent full signed vertices and slope hull, not wedge summation.
    return [tuple(sum(s*v[k] for s,v in zip(signs,G)) for k in range(3))
            for signs in product((-1,1),repeat=len(G))]

rng=Random(679)
zeros=0
for case in range(96):
    n=tuple(rng.randint(-2,2) for _ in range(3))
    if n==(0,0,0):
        n=(0,0,1)
    def randvec():
        return tuple(rng.randint(-3,3) for _ in range(3))
    g=[randvec() for _ in range(case%4)]
    k=[randvec() for _ in range(case%3)]
    if case%8==7:
        g=[n,n]
    # Arbitrary rational orthogonal basis of n^perp, not normalized.
    e=(n[1],-n[0],0) if any(n[:2]) else (1,0,0)
    f=(n[1]*e[2]-n[2]*e[1],n[2]*e[0]-n[0]*e[2],n[0]*e[1]-n[1]*e[0])
    def projected_hull_area(G):
        return hull_area([tuple(sum(u*w for u,w in zip(x,v)) for v in (e,f))
                          for x in vertices(G)])
    mixed=(projected_hull_area(g+k)-projected_hull_area(g)-projected_hull_area(k))/2
    area_scale_squared=sum(w*w for w in e)*sum(w*w for w in f)
    jump=F((case%5)+1,2)
    expected=(mixed*jump/12)**2/area_scale_squared
    seen=A.projected_atom_square(n,g,k,jump)
    assert seen==expected and seen>=0
    zeros+=not seen
    if case%12==0:
        assert A.projected_atom_square(tuple(-3*w for w in n),k,g,jump)==seen

# Disk transverse mixture: direct angular/polar ellipse integration for
# d=(1,0,1)/sqrt(2) yields area pi/sqrt(2), unlike the d=e_y segments.
N=8192
area=sum(0.5/(2*(sin_angle)**2+1*(cos_angle)**2)
         for sin_angle,cos_angle in
         ((__import__("math").sin(2*pi*j/N),__import__("math").cos(2*pi*j/N))
          for j in range(N)))*2*pi/N
assert isclose(area,pi/sqrt(2),rel_tol=1e-13)
assert area/6>1/3

# Direct second derivative quadratures in physical coordinates, not CDF.
def num(lo,hi,s):
    N=5000
    d=(hi-lo)/N
    return d*sum(s*s/((lo+(i+.5)*d)**2+s*s)**1.5 for i in range(N))
boxes=[
    ((-1,2),(-1,2),.17,.44),
    ((1,2),(-1,1),.03,.12),
    ((1,2),(1,2),.1,.1),
    ((-1,1),(1,2),.22,.38)]
for x,z,b,c in boxes:
    assert isclose(A.cap_atom_box(x,z,b,c),num(*x,b)*num(*z,c)/12,rel_tol=1e-7)
b=1e-6
assert isclose(A.cap_atom_box((-1,1),(-1,1),b,b),1/3,rel_tol=2e-12)
assert isclose(A.cap_atom_box((1,2),(-1,1),b,b)/b**2,1/16,rel_tol=2e-12)
assert isclose(A.cap_atom_box((1,2),(1,2),b,b)/b**4,3/256,rel_tol=2e-12)
assert A.cap_atom_box((1,2),(-1,1),0,b)==0
assert A.cap_atom_box((-1,1),(1,2),0,0)==0
assert A.cap_atom_box((-1,1),(1,2),0,.5)>0
print(f"#679: 96 exact slope-hull/atom checks ({zeros} degenerate), disk and")
print("four true cap quadratures, three scale regimes and one-sided collapse pass")

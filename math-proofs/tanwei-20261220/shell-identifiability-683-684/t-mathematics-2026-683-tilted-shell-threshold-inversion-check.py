"""Author replay for #683; uses actual rational slope hulls."""
from fractions import Fraction as F
from itertools import combinations,product
from math import pi,sin,exp,log,isclose
from pathlib import Path
from random import Random
import importlib.util
import sys
if "_a206" not in sys.modules:
    spec=importlib.util.spec_from_file_location("_a206",Path(__file__).with_name(
        "t-tool-2026-tilted-shell-threshold-inversion.py"))
    m=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    sys.modules["_a206"]=m
A=sys.modules["_a206"]

def cross(v,w):
    return v[0]*w[1]-v[1]*w[0]

def tri(a,b,c):
    return cross((b[0]-a[0],b[1]-a[1]),(c[0]-a[0],c[1]-a[1]))

def area(points):
    pts=sorted(set(points))
    lo=[];hi=[]
    for seq,H in ((pts,lo),(pts[::-1],hi)):
        for p in seq:
            while len(H)>1 and tri(H[-2],H[-1],p)<=0:
                H.pop()
            H.append(p)
    poly=lo[:-1]+hi[:-1]
    if len(poly)<3:
        return F(0)
    return abs(F(sum(cross(v,w) for v,w in zip(poly,poly[1:]+poly[:1])),2))

def actual_slopes(f,p):
    scores=[u*p[0]+v*p[1]+w for u,v,w in f]
    m=max(scores)
    return [(u,v) for (u,v,w),z in zip(f,scores) if z==m]

def mixed(f,g,p):
    p1=actual_slopes(f,p)
    p2=actual_slopes(g,p)
    return (area([(x+u,y+v) for (x,y),(u,v) in product(p1,p2)])-area(p1)-area(p2))/2

rng=Random(683)
npoints=0
for a,b in [(F(1),F(1)),(F(1),F(2)),(F(1,3),F(5,4)),(F(11,10),F(6,5))]:
    for j in range(24):
        t=F(rng.randrange(10),5)
        s=F(rng.randrange(10),3)
        if j%4==0:
            s=(a,b)[j%8==0]*t
        f=[(0,0,0),(1,0,-s),(0,1,-s)]
        g=[(0,0,0),(1/a,0,-t),(0,1/b,-t)]
        point,weight=A.shell_point(a,b,s,t)
        assert mixed(f,g,point)==weight
        # Candidate overlay vertices from all equality lines, including
        # coincidence/boundary cases by taking nonparallel pairs.
        lines=[(u[0]-v[0],u[1]-v[1],v[2]-u[2])
               for funcs in (f,g) for u,v in combinations(funcs,2)]
        for l,m in combinations(lines,2):
            d=cross(l[:2],m[:2])
            if d:
                p=((l[2]*m[1]-l[1]*m[2])/d,(l[0]*m[2]-l[2]*m[0])/d)
                assert mixed(f,g,p)==(weight if point==p else 0)
                npoints+=1

ct=0
for _ in range(48):
    a=F(rng.randrange(1,7),3)
    b=a+F(rng.randrange(0,6),4)
    M=[[(F(rng.randrange(9),4),F(rng.randrange(6),7)) for j in range(7)] for i in range(2)]
    atoms=A.atomic_pushforward(a,b,*M)
    for k in range(5):
        u,v=F(rng.randrange(10),3),F(rng.randrange(10),5)
        left=sum(m for (x,y),m in atoms.items() if y<=u and x<=a*v)
        s,t,w=A.observation_cut(a,b,u,v)
        right=w*sum(v for p,v in M[0] if p<=s)*sum(v for p,v in M[1] if p<=t)
        assert left==right
        ct+=1

def C1(r):
    return r**2
def C2(r):
    return F(1,(r.denominator+r.numerator-1)//r.numerator) if r<=1 else F(1)
for a,b in ((F(1),F(2)),(F(7,6),F(5,4)),(F(1,3),F(10,9))):
    for color,N in ((1,C1),(2,C2)):
        for s,t in ((F(1,6400),F(7,29)),(F(5,22),F(1,20)),(F(7,19),F(7,19))):
            value=F(1)
            for (u1,v1),(u0,v0) in A.inverse_queries(a,b,color,s,t):
                assert a*v1<u1<b*v1 and a*v0<u0<b*v0
                assert (v1==v0 if color==1 else u1==u0)
                value *= C1(u1)*C2(v1)/(C1(u0)*C2(v0))
            assert value==N(t)/N(s)

# Identical full physical laws although input curvatures individually non-RV.
# (1) Positive density, log-level phases, exactly cancelling oscillation.
epsilon=.25
for sign in (-1,1):
    level=[pi/2+2*pi*n for n in (2,4,8)]
    for L in level:
        factor=exp(sign*epsilon*(sin(-L+pi)-sin(-L)))
        other=exp(-sign*epsilon*(sin(-L+pi)-sin(-L)))
        assert isclose(factor,exp(sign*.5),rel_tol=1e-12)
        assert isclose(factor*other,1.,rel_tol=1e-14)
# (2) Exact atomic comparison in stepped CDFs: use rational complementary
# products sampled on any ordered decreasing thresholds, plus above phase test.
T=[F(1,n) for n in range(1,16)]+[F(0)]
C=[]
for ex in (1,2):
    vals=[t**ex for t in T]
    C.append([(T[i],vals[i]-vals[i+1]) for i in range(len(T)-1)])
rev=[[(t,9*w) for t,w in C[0]],[(t,w/9) for t,w in C[1]]]
assert A.atomic_pushforward(1,1,*C)==A.atomic_pushforward(1,1,*rev)
# Distinct univariate distributions not just scaling, with same product
# at every threshold (positive monotone factors).
# Nonmonomial complementary factors A(t)=t(1+t)/2, B(t)=2t^2/(1+t).
polys=(lambda t:t*(1+t)/2,lambda t:2*t*t/(1+t))
C_alt=[[(T[i],p(T[i])-p(T[i+1])) for i in range(len(T)-1)] for p in polys]
assert A.atomic_pushforward(1,1,*C)==A.atomic_pushforward(1,1,*C_alt)
assert C[0]!=C_alt[0] and C[1]!=C_alt[1]

print(f"#683: 96 exact shell inputs, {npoints} actual slope-hull node checks,")
print(f"{ct} atomic rectangle cuts, 18 inverse chains and complete-law collapse controls pass")

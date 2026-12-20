"""Author replay #686 using exact actual 2D slope polygons on z=r."""
from fractions import Fraction as F
from itertools import combinations,product
from collections import defaultdict
from pathlib import Path
from random import Random
import importlib.util
import sys
if "_a209" not in sys.modules:
    s=importlib.util.spec_from_file_location("_a209",Path(__file__).with_name(
        "t-tool-2026-polytope-negative-leaf-inversion.py"))
    m=importlib.util.module_from_spec(s)
    s.loader.exec_module(m)
    sys.modules["_a209"]=m
A=sys.modules["_a209"]

def det(a,b):
    return a[0]*b[1]-a[1]*b[0]
def turn(a,b,c):
    return det((b[0]-a[0],b[1]-a[1]),(c[0]-a[0],c[1]-a[1]))
def area(points):
    P=sorted(set(points))
    lo=[];hi=[]
    for seq,H in ((P,lo),(P[::-1],hi)):
        for p in seq:
            while len(H)>1 and turn(H[-2],H[-1],p)<=0:
                H.pop()
            H.append(p)
    H=lo[:-1]+hi[:-1]
    return abs(F(sum(det(a,b) for a,b in zip(H,H[1:]+H[:1])),2)) if H else F(0)
def slopes(H,p):
    v=[a*p[0]+b*p[1]+c for a,b,c in H]
    return [z[:2] for z,w in zip(H,v) if w==max(v)]
def mix(f,g,p):
    U,V=slopes(f,p),slopes(g,p)
    if len(set(U))==1 or len(set(V))==1:
        return F(0)  # translating a single summand does not change area
    return (area([(a+c,b+d) for (a,b),(c,d) in product(U,V)])-area(U)-area(V))/2

def full_atoms(A0,s,t,r):
    f=[(0,0,0)]+[(a,b,c*r-s) for a,b,c in A0]
    g=[(0,0,0),(1,0,-t),(0,1,-t)]
    eq=[(u[0]-v[0],u[1]-v[1],v[2]-u[2]) for H in (f,g)
        for u,v in combinations(H,2)]
    nodes=set()
    for a,b in combinations(eq,2):
        D=det(a[:2],b[:2])
        if D:
            nodes.add(((a[2]*b[1]-a[1]*b[2])/D,(a[0]*b[2]-a[2]*b[0])/D))
    return {p:w/3 for p in nodes if (w:=mix(f,g,p))}

B=[(0,0,0),(1,0,0),(0,1,0),(0,0,F(1,4)),
   (F(1,2),0,F(1,2)),(F(1,8),0,F(3,8))]
rng=Random(686)
nq=0
for k in range(80):
    if k%5==0:
        C=[tuple(map(F,v)) for v in B]
    else:
        C=[(F(0),)*3,(F(1),F(0),F(0)),(F(0),F(1),F(0))]
        for i in range(3):
            v=[F(rng.randrange(5)) for _ in range(3)]
            denom=max(sum(v),F(1))+rng.randrange(3)
            C.append(tuple(x/denom for x in v))
    s,t,r=[F(rng.randrange(9),3) for _ in range(3)]
    M=full_atoms(C,s,t,r)
    assert sum(M.values())==F(1,6)
    neg={x:w for (x,y),w in M.items() if x<0 and y==t}
    assert neg==A.negative_atoms(C,s,t,r)
    assert all(y==t for x,y in M if x<0)
    a,b=A.floor_ceiling(C,t,r)
    if a<b:
        # Include possible inherited roof kink and real curvature threshold.
        for q in set(q for q in ((a+b)/2,s,r/3) if a<q<b):
            x,der,anchor=A.neg_inverse(C,t,r,q)
            assert sum(w for y,w in neg.items() if anchor<y<=x)==(der/6 if s<=q else 0)
            nq+=1
    K=A.roof_parameters(C)["K"]
    for u in [r,max(r,s,t),max(r,s,t)/2,max(r,s,t)+1]:
        if u>0 and r<=u:
            val=sum(w for (x,y),w in M.items() if -K*u<=x<=u and -K*u<=y<=u)
            assert val==(F(1,6) if max(s,t)<=u else 0)

# Actual sparse blind bands; move positive atoms in every gap preserving
# the entire negative-branch measure for a distribution of t's and r's.
r=[F(1,4**n) for n in range(1,8)]
T=[(F(1,k), F(1,k*(k+1))) for k in (3,6,13,23,47,79,177)]
R=[(s,F(1,2**n)) for n,s in enumerate(r,1)]
V=[(3*s/16,w) for s,w in R]
W=[(7*s/32,w) for s,w in R]
assert A.negative_pushforward(B,V,T,R)==A.negative_pushforward(B,W,T,R)
assert V!=W
# But their fixed-u full windows truly differ for some u, even with
# sparse r. Verify exact hull masses after integrating a finite atomic law.
u=F(13,64)*r[0]
truth=[]
Tc=(T[0],T[3],T[-1])
Rc=(R[0],R[2],R[4])
for V0 in (V[:4],W[:4]):
    mass=F(0)
    for (s,a),(t,b),(rr,c) in product(V0,Tc,Rc):
        if rr>u:
            continue
        K=A.roof_parameters(B)["K"]
        M=full_atoms(B,s,t,rr)
        mass+=a*b*c*sum(w for (x,y),w in M.items() if -K*u<=x<=u and -K*u<=y<=u)
    expected=sum(w for s,w in V0 if s<=u)*sum(w for t,w in Tc if t<=u)*sum(w for rr,w in Rc if rr<=u)/6
    assert mass==expected
    truth.append(mass)
assert truth[0]!=truth[1]

# Different active roofs: both extra points really attained for x<0.
assert A.neg_inverse(B,F(1,8),1,F(3,10))[1]==F(1,8)
assert A.neg_inverse(B,F(1,8),1,F(2,5))[1]==F(1,2)
D=[(0,0,0),(1,0,0),(0,1,0),(0,0,F(1,2)),(F(3,5),0,F(3,10))]
for t,r in product(map(F,range(4)),repeat=2):
    lo,hi=A.floor_ceiling(D,t,r)
    assert lo==hi and not A.negative_atoms(D,F(1,2),t,r)

print(f"#686: 80 actual slope-hull kernels and {nq} inverse-level checks;")
print("bounded full boxes, sparse negative-only ambiguity and genuine floor controls passed")

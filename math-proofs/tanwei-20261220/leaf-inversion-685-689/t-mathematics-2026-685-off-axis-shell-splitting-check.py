"""Author replay #685; rational actual slope polygons on the z=r ridge."""
from fractions import Fraction as F
from itertools import combinations,product
from random import Random
from pathlib import Path
import importlib.util
import sys
if "_a208" not in sys.modules:
    s=importlib.util.spec_from_file_location("_a208",Path(__file__).with_name(
        "t-tool-2026-off-axis-shell-splitting.py"))
    m=importlib.util.module_from_spec(s)
    s.loader.exec_module(m)
    sys.modules["_a208"]=m
A=sys.modules["_a208"]

def det(a,b):
    return a[0]*b[1]-a[1]*b[0]
def turn(a,b,c):
    return det((b[0]-a[0],b[1]-a[1]),(c[0]-a[0],c[1]-a[1]))
def area(points):
    P=sorted(set(points))
    lo=[];hi=[]
    for seq,V in ((P,lo),(P[::-1],hi)):
        for a in seq:
            while len(V)>1 and turn(V[-2],V[-1],a)<=0:
                V.pop()
            V.append(a)
    H=lo[:-1]+hi[:-1]
    return abs(F(sum(det(p,q) for p,q in zip(H,H[1:]+H[:1])),2)) if H else F(0)
def slopes(f,p):
    scores=[a*p[0]+b*p[1]+c for a,b,c in f]
    return [u[:2] for u,w in zip(f,scores) if w==max(scores)]
def mix(f,g,p):
    U=slopes(f,p)
    V=slopes(g,p)
    return (area([(a+c,b+d) for (a,b),(c,d) in product(U,V)])-area(U)-area(V))/2

rng=Random(685)
nodes=0
for case in range(144):
    theta=(F(1,4),F(1,3),F(1,2),F(2,3),F(3,4))[case%5]
    s,t,r=[F(rng.randrange(10),3) for j in range(3)]
    if case%8==0: r=max(s,t)
    if case%8==1: s=theta*t+(1-theta)*r
    if case%8==2: s=t
    f=[(0,0,0),(1,0,-s),(0,1,-s),(theta,0,(1-theta)*r-s)]
    g=[(0,0,0),(1,0,-t),(0,1,-t)]
    X=A.split_atoms(theta,s,t,r)
    assert sum(X.values())==F(1,6)
    for p,m in X.items():
        assert mix(f,g,p[:2])/3==m
    gs=g+[(theta,0,(1-theta)*r-t)]
    W=A.symmetric_split_atoms(theta,s,t,r)
    assert W==A.symmetric_split_atoms(theta,t,s,r)
    assert sum(W.values())==F(1,6)
    for p,m in W.items():
        assert mix(f,gs,p[:2])/3==m
    L=[(a[0]-b[0],a[1]-b[1],b[2]-a[2])
       for H in (f,g) for a,b in combinations(H,2)]
    for a,b in combinations(L,2):
        w=det(a[:2],b[:2])
        if w:
            xy=((a[2]*b[1]-a[1]*b[2])/w,(a[0]*b[2]-a[2]*b[0])/w)
            assert mix(f,g,xy)/3==X.get((*xy,r),0)
            nodes+=1

ct=0
for _ in range(44):
    theta=F(rng.randrange(1,5),6)
    lo=F(rng.randrange(3,6))
    hi=lo+2
    xi=(1-theta)*lo*F(rng.randrange(1,6),6)
    eta=xi*F(rng.randrange(1,7),6)
    V=[[(F(rng.randrange(1,17),6),F(rng.randrange(1,7),5)) for j in range(6)] for i in range(2)]
    R=[(F(rng.randrange(1,30),4),F(rng.randrange(1,7),6)) for j in range(7)]
    M=A.atomic_pushforward(theta,*V,R)
    obs=sum(w for p,w in M.items() if A.normalized_observation_window(theta,p,xi,eta,lo,hi))
    true=theta/6*sum(w for t,w in V[0] if t<=xi)*sum(w for t,w in V[1] if t<=eta)*sum(w for r,w in R if lo<r<=hi)
    assert obs==true
    ct+=1

# Envelope and actual witness: independent exhaustive box selections on
# normalized matrices simple enough to exhibit all potential maxima.
for n in (2,3,4):
    for c in (F(0),F(1,4),F(1,2),F(1)):
        C=[[F(1) if i==j else c for j in range(n)] for i in range(n)]
        for i in range(n):
            for j in range(n):
                p=[F(0)]*n
                p[j]=F(1,2)
                x=A.row_envelope_witness(C,i,p)
                expected=(i==j or c>=F(1,2))
                assert (x is None)==expected
                if x is not None:
                    assert x[i]==1 and p[j]*x[j]>x[i]
                    assert all(x[J]>=C[J][K]*x[K] for J,K in product(range(n),repeat=2))
# Full collapse: all rows see e_1,e_2,e_3 at same argmax on the diagonal;
# every rational point of the common simplex is inert, exterior not.
U=[[1]*3 for _ in range(3)]
for i in range(3):
    assert A.row_envelope_witness(U,i,(F(1,3),F(1,3),F(1,3))) is None
    assert A.row_envelope_witness(U,i,(F(1,2),F(1,2),F(1,2)))==(1,1,1)

print(f"#685: 144 asymmetric and 144 symmetric true split cases, {nodes} independent slope-hull nodes,")
print(f"{ct} actual atomic inverse windows, closure-envelope/full collapse controls pass")

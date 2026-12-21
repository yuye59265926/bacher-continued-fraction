"""Author cold replay #864; adjacent A387 plus Python standard library."""
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
import random,runpy
A=runpy.run_path(str(Path(__file__).with_name("t-tool-2026-capacitated-grid-contraction.py")))
family,layout,F,dot,sub,shift=(A[k] for k in
    ("grid_family","sparse_layout","sink_flow","dot","minus","shift"))

def verify(data,S):
    X,upper=layout(data,S)
    D=data["d"];k=data["k"];t=data["t"];s=data["s"]
    assert set(X)==data["vertices"] and set(upper)==set(data["edges"])
    assert all(len(X[p])==2*k+1 for p in data["vertices"]-set(data["targets"]))
    chosen={data["leaf"][i] for i in S}
    for p,(a,b,m,h) in data["targets"].items():
        if p in chosen:
            assert X[p]==(a,b,m,h)
        assert dot(b,b,D)==s*s*m and 0<h<t/100
    for (u,v),B in upper.items():
        assert B<1
        if v in chosen:
            a,b,m,h=X[v]
            c=sub(X[u][:-1],a)
            rad=dot(c,c,D)+dot(b,b,D)/m+h*h
            sign=2*dot(c,b,D)
            # Exact comparison of rad - sign/sqrt(m) <= B.
            assert rad>=B and sign>=0 and sign*sign>=m*(rad-B)**2
        else:
            diff=sub(X[u][:-1],X[v][:-1])
            assert dot(diff,diff,D)==B
    return len(upper)

ncase=0; ntotal=0
rng=random.Random(184)
for k,n,M in ((2,4,4),(2,7,9),(3,4,8),(3,5,8),(4,4,16)):
    data=family(k,n,M); V=data["V"]; E=data["E"]
    assert len(data["targets"])==n**k
    assert len(data["vertices"])==2*n**k+3*len(E)
    t=data["t"];s=data["s"];d=data["d"]
    assert s>1+t/10
    # Independently audit exact spatial equilibrium and its symbolic
    # leaf-work coefficient (the only term involving sqrt(m)).
    zero=(Q(0),)*(2*k)
    B={v:zero for v in V}
    for (u,v),c in data["chain"].items():
        p=data["x"][u];q=data["x"][v];a=tuple(e/4 for e in sub(q,p))
        assert dot(a,a,d)==1 and A["plus"](p,A["scale"](4,a))==q
        B[u]=A["plus"](B[u],a);B[v]=sub(B[v],a)
    delta=set()
    for v,p in data["leaf"].items():
        a,b,m,h=data["targets"][p]
        assert sub(a,A["scale"](s,data["x"][v]))==zero
        assert A["plus"](B[v],A["scale"](1/s,b))==zero
        assert dot(B[v],B[v],d)==m and dot(A["scale"](-1,B[v]),b,d)==s*m
        delta.add(h)
    assert len(delta)==len(V)
    cases=[]
    if (k,n)==(2,4):
        for j in range(3):
            cases.extend(combinations(V,j))
        # All small cut inequalities in the 16-point macro host.
        for j in range(1,5):
            for U in combinations(V,j):
                S=set(U)
                z=sum((u in S)!=(v in S) for u,v in E)
                assert (10*z)**k>=j**(k-1)
    cases.append(tuple(v for v in V if all(c<2 for c in v))[:M])
    cases.append(tuple(V[-M:]))
    for size in (1,M//2,M):
        cases.extend(rng.sample(V,size) for _ in range(3))
    for S in cases:
        ntotal+=verify(data,S);ncase+=1

F0,ok,U=F(range(4),[(0,1),(1,2),(2,3)],{1:2,2:2},1)
assert not ok and U=={1,2}
F1,ok,U=F(range(4),[(0,1),(1,2),(2,3)],{1:2,2:2},2)
assert ok and not U and abs(F1[0,1])==2
try:
    A["prescribed_projections"]([((1,0),0),((2,0),1)],(1,1))
except ValueError:
    pass
else:
    raise AssertionError("dependent directions were accepted")
print("%d exact sparse layouts; %d audited unit edges; 5 induced grid geometries; full 16-hub cut audit and capacity/rank controls."%(ncase,ntotal))

"""Author cold replay #865. Dependencies A388 and A387 next to this file."""
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
import random,runpy
A=runpy.run_path(str(Path(__file__).with_name("t-tool-2026-expansion-terminal-obstruction.py")))
build,place,cert,dot,sub=(A[k] for k in
    ("build","place","laplacian_gap_certificate","dot","minus"))

def cover(m,seed):
    r=random.Random(seed)
    V=[(i,j) for i in range(4) for j in range(m)];E=[]
    for a,b in combinations(range(4),2):
        p=list(range(m));r.shuffle(p)
        E.extend(((a,j),(b,p[j])) for j in range(m))
    return V,E,{(i,j):i for i,j in V}

def verify(data,S):
    Y,L,E2,B2=place(data,S);D=data["D"];t=data["t"];s=data["s"]
    assert s>1+t/3 and data["affine_dim"]==3
    assert all(q<1 for q in list(E2.values())+list(B2.values()))
    for (u,v),val in E2.items():
        z=sub(Y[u][:-1],Y[v][:-1]);assert dot(z,z,D)==val
    for v in data["V"]:
        a,b,m,h=data["targets"][v]
        ps=sub(Y[v][:-1],a)
        if v in S:
            assert L[v]==(a,b,m,h) and dot(b,b,D)==s*s*m and 0<h<t/100
            w=dot(ps,ps,D)+dot(b,b,D)/m+h*h
            c=2*dot(ps,b,D)
            assert w>=B2[v] and c>=0 and c*c>=m*(w-B2[v])**2
        else:
            assert L[v]==Y[v] and B2[v]==0
    return len(E2)+len(B2)

rng=random.Random(2893)
layouts=vol=0
seeds=[]
for m in (1,2,3,5,8,12):
    for seed in range(70):
        V,E,col=cover(m,seed)
        ok,piv=cert(V,E,Q(1,8))
        if ok:
            seeds.append(seed)
            assert min(piv)>0
            break
    else:raise AssertionError("no spectral certificate for small cover")
    M=len(V)//2;data=build(V,E,M,color=col,gap=Q(1,8))
    assert data["h"]==Q(1,16) and data["cap"]==96
    assert data["t"]/3 > Q(1,6000000)
    for v in V:
        a,b,m0,h=data["targets"][v]
        B=tuple(sum(data["X"][w][i]-data["X"][v][i] for w in data["A"][v]) for i in range(4))
        assert m0==6 and A["plus"](B,A["scale"](1/data["s"],b))==(0,0,0,0)
        assert dot(B,B,data["D"])==6
    if m<=3:
        for j in range(1,M+1):
            for U in combinations(V,j):
                S=set(U);q=sum((v in S)!=(w in S) for v,w in E)
                assert q*16>=j
    choices = [(),V[:M],V[-M:]]
    if m<=2:
        for j in range(1,M+1):choices.extend(combinations(V,j))
    for j in (1,M//2,M):
        choices.extend(rng.sample(V,j) for _ in range(4))
    for S in choices:
        vol+=verify(data,S);layouts+=1

V=list(range(14));E=[(i,i+1) for i in range(13)]
ok,_=cert(V,E,Q(1,8))
assert not ok
data=build(V,E,6,h=Q(1))
try:place(data,range(6))
except ValueError as e:assert "blocking cut" in str(e)
else:raise AssertionError("false cut hypothesis ignored")
V,E,col=cover(1,0)
try:build(V,E,2,h=1,color={v:0 for v in V})
except ValueError:pass
else:raise AssertionError("noninjective star coloring accepted")
print("6 certified K4 covers (seeds %s); %d exact sparse layouts; %d actual unit-edge audits; gap, cut and coloring controls."%(seeds,layouts,vol))

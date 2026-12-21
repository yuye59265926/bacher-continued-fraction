"""Exact weighted/cut and coarse-kernel replay #872; adjacent A395 only."""
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
import random,runpy
A=runpy.run_path(str(Path(__file__).with_name("t-tool-2026-property-a-terminal-certificate.py")))
cut,build,place,flow,dot,sub=(A[k] for k in
    ("measure_cut_bound","build","place","weighted_flow","dot","minus"))
rng=random.Random(182)
cases=edges=0
for n,kind,M in ((4,"tetra",2),(6,"cycle",3),(7,"path",4),(8,"square",3),(12,"chords",4)):
    V=list(range(n))
    if kind=="tetra":E=list(combinations(V,2))
    else:
        E=[(u,u+1) for u in range(n-1)]
        if kind!="path":E.append((0,n-1))
        if kind in ("square","chords"):
            E.extend((u,u+n//2) for u in range(n//2))
    mass={u:Q(rng.randint(1,12),rng.randint(1,8)) for u in V}
    alpha,U=cut(V,E,mass,M)
    d=build(V,E,mass,M,alpha,exhaustive=True)
    for q in range(1,M+1):
        for U0 in combinations(V,q):
            W=set(U0)
            beta=sum(c for (u,v),c in d["c"].items() if (u in W)!=(v in W))
            assert beta>=d["kappa"]*sum(d["m"][v] for v in W)
    p=d["targets"]; X=d["X"]; B=d["B"]; s=d["s"];t=d["t"]
    assert d["ambient"]<=d["Delta"]**2
    assert s-t/100>1+t/3
    for v,(a,b,m,h) in p.items():
        assert a==A["scale"](s,X[v]) and b==A["scale"](-s,B[v]) and dot(B[v],B[v])==m
        assert dot(A["scale"](-1,B[v]),b)==s*m and 0<h<t/100
    jobs=[(),U,V[:M],V[-M:]]
    for q in range(1,M+1):
        if n<=7:jobs.extend(combinations(V,q))
        jobs.extend(rng.sample(V,q) for _ in range(3))
    for S in jobs:
        Y,L,e2,l2=place(d,S)
        for (u,v),z in e2.items():
            dy=sub(Y[v][:-1],Y[u][:-1]);assert dot(dy,dy)==z<1
        for v,z in l2.items():
            if v in S:
                a,b,m,h=L[v];assert L[v]==p[v]
                dy=sub(Y[v][:-1],a)
                rad=dot(dy,dy)+dot(b,b)/m+h*h;g=2*dot(dy,b)
                assert rad>=z and g>=0 and g*g>=m*(rad-z)**2 and z<1
            else:assert L[v]==Y[v] and z==0
        cases+=1;edges+=len(e2)+len(l2)
good,C=flow(range(4),{(0,1):Q(1,2),(1,2):1,(2,3):Q(1,2)},{1:1,2:1})
assert good is None and C=={1,2}
try:
    build(range(6),[(i,i+1) for i in range(5)],{i:1 for i in range(6)},5,10,exhaustive=True)
except ValueError:pass
else:raise AssertionError("false unweighted expansion accepted")
try:
    place(build(range(10),[(i,i+1) for i in range(9)],{i:1 for i in range(10)},9,100),range(9))
except ValueError as e:assert "cut" in str(e)
else:raise AssertionError("false weighted expansion produced a layout")

for L in (1,2,4,6):
    V=list(range(21));parts=[]
    for i in range(L+1):
        block={}
        for u in V:
            q,j=divmod(u+i,L+1)
            if j<L:block.setdefault(q,set()).add(u)
        parts.append((Q(1,L+1),list(block.values())))
    nu,gap,l1=A["kernels_from_sparse"](V,lambda x,y:abs(x-y),1,L,parts)
    assert gap==Q(1,L+1) and l1<=4*gap
    assert all(sum(nu[u].values())==1 and all(abs(u-v)<=L for v in nu[u]) for u in V)
print("%d weighted sparse layouts, %d actual edge bounds, 5 exhaustive weighted cut hosts, 4 sparse-cover kernels, typed cut controls."%(cases,edges))

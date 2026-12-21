"""Author cold replay #876. A399, A398, A389, A395, A387 adjacent."""
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
import random,runpy
A=runpy.run_path(str(Path(__file__).with_name("t-tool-2026-planar-weighted-fork-tree.py")))
build,place,sgn,same=(A["build"],A["place"],A["B"]["linear_radical_sign"],A["B"]["same_point"])
D=A["D"];dot,sub,mul=A["dot"],A["sub"],A["scale"]
r=random.Random(1987)
cases=ne=0
for M in (1,2,3,4,8,16):
    d=build(M);Y=d["X"];T=d["targets"];W=d["weights"];mu=d["dyadic"];L=d["log_bound"]
    V=list(mu);E=[(v,w) for v,w,i in d["host_edges"]];P=d["permanent"];J=d["chains"]
    assert len(W)+len(T)==len(Y)+len(T)-1
    assert len(set(Y)|{(2,v) for v in T})==len(Y)+len(T)
    assert not any(same(x,y) for x,y in combinations(T.values(),2))
    assert d["s"]-d["t"]/100>1+Q(1,192*181**2*L*L)
    mass={v:Q(0) for v in V}
    for u,v in E:
        mass[u]+=mu[v];mass[v]+=mu[v]
        p=J[u,v]
        assert all(W[p[i],p[i+1]]==(mu[v] if i==7 else mu[u]) for i in range(8))
    A0={v:set() for v in Y}
    for v,w in W:
        A0[v].add(w);A0[w].add(v)
    assert max(len(A0[v])+(v in T) for v in Y)<=3 and all(len(A0[v])==3 for v in P)
    ts=list(T)
    jobs=[[],ts[:M],ts[-M:],r.sample(ts,M//2)]
    jobs.extend(r.sample(ts,M) for _ in range(6))
    for sel in jobs:
        S=set(sel);U=S|set(r.sample(list(P),r.randint(0,len(P))))
        beta=sum(w for (a,b),w in W.items() if (a in U)!=(b in U))
        vv={v[1] for v in U if v[0]==0}
        close={v for v in vv if any(w in U for w in A0[0,v])}
        assert len(close)<=len(S)
        b0=sum(mu[v] for u,v in E if (u in close)!=(v in close))
        assert b0<=beta and sum(mass[v] for v in close)<=4*L*b0
        assert sum(d["m"][v] for v in U)<=86*L*beta
        x,y,b=place(d,S)
        for (u,v),val in b.items():
            z=sub(x[v],x[u]);assert dot(z,z,D)==val<1
        for v in T:
            if v in S:
                a,c,m=y[v];assert y[v]==T[v]
                k=sub(x[v],a)
                assert sgn(dot(k,k,D)+dot(c,c,D)/m-1,-2*dot(k,c,D),m)<0
                assert dot(c,c,D)==d["s"]**2*m
            else:assert y[v]==x[v]
        cases+=1;ne+=len(b)+len(T)
bad=build(3);bad["K"]=0
try:A["binary_flow"](bad,[])
except ValueError as e:assert "blocking cut" in str(e)
else:raise AssertionError("boundary solver accepted unsupplied branches")
print("%d pure planar weighted-tree layouts, %d actual unit edge checks, 6 depths; true cut, same-dimensional radical targets and insufficient-flow control."%(cases,ne))

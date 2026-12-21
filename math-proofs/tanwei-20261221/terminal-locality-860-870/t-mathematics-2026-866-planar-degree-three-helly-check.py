"""Author cold replay #866. A389, A388 and A387 must be adjacent."""
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
import random,runpy

P=Path(__file__)
A=runpy.run_path(str(P.with_name("t-tool-2026-planar-folded-wire.py")))
B=runpy.run_path(str(P.with_name("t-tool-2026-expansion-terminal-obstruction.py")))
build,place,wire,dot,minus,plus=(A[k] for k in ("build","place","wire","dot","minus","plus"))
D=(1,3);cert=B["laplacian_gap_certificate"]

def lift(m,seed):
    R=random.Random(seed)
    v=[(j,i) for j in range(6) for i in range(m)]
    E=[]
    for a in range(3):
        for b in range(3):
            p=list(range(m));R.shuffle(p)
            E.extend(((a,i),(3+b,p[i]),(a+b)%3) for i in range(m))
    return v,E

def audit(data,S):
    y,L,f=place(data,S)
    X=data["free"];P=data["targets"]; h=data["stubs"];s=data["s"];t=data["t"]
    assert set(y)==set(X)|{(2,v) for v in h}
    for (u,v),l in L.items():
        a=minus(y[v],y[u]);assert dot(a,a,D)==l<1
    for u,p in P.items():
        assert y[(2,u)] == (p if u in S else y[u])
        a=A["scale"](s,minus(X[u],h[u]))
        eta=minus(p,a)
        assert 0<eta[0]<t/100 and eta[1]==0
    assert s-t/100>1+Q(1,64000000)
    for u in data["branch"]:
        ef=sum(v for (a,b),v in f.items() if a==u)-sum(v for (a,b),v in f.items() if b==u)
        assert ef==-3
    return len(L)

r=random.Random(177)
checks=edges=0;seeds=[]
for m in (1,2,3,5,8):
    for seed in range(100):
        V,E=lift(m,seed)
        ok,piv=cert(V,[(u,v) for u,v,c in E],Q(1,6))
        if ok:seeds.append(seed);break
    else:raise AssertionError("finite lift has no comparison spectral certificate")
    data=build(V,E,Q(1,12),capacity=700)
    n=len(V);N=len(data["free"]);S=list(data["stubs"])
    assert N==23*n//2 and len(S)==21*n//2
    assert Q(4)*data["cut_upper"]/data["ratio"]<=700
    # Exact transfer checks on actual cuts, including fully bounded paths.
    for _ in range(20):
        W=set(r.sample(list(data["free"]),r.randint(1,N-1)))
        c=sum((u in W)!=(v in W) for u,v in data["spine"])
        assert 145*c>=min(len(W),N-len(W))
    if m==1:
        for k in range(1,n):
            for U in combinations(V,k):
                W=set(U)
                assert sum((u in W)!=(v in W) for u,v,_ in E)*12>=min(k,n-k)
    jobs=[[],S[:data["M"]],S[-data["M"]:]]
    for k in (1,data["M"]//2,data["M"]):
        jobs.extend(r.sample(S,k) for _ in range(6))
    for T in jobs:
        edges+=audit(data,set(T));checks+=1

try:
    A["junction_projection"]([(A["HEX"][j],q) for j,q in ((0,1),(2,1),(4,-1))])
except ValueError:pass
else:raise AssertionError("unbalanced trivalent projections accepted")
V,E=lift(1,0)
g=build(V,E,Q(1,12),capacity=0)
try:place(g,[])
except ValueError as e:assert "blocking cut" in str(e)
else:raise AssertionError("zero routing capacity cannot supply the branch nodes")
try:build(V,[(u,v,0) for u,v,c in E],Q(1,12))
except ValueError:pass
else:raise AssertionError("invalid edge coloring accepted")
print("%d actual planar layouts; %d exact unit-edge checks; 5 spectral-certified K3,3 covers %s; three branch/capacity/color controls."%(checks,edges,seeds))

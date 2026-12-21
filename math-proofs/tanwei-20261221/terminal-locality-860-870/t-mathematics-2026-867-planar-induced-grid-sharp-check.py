"""Author cold replay #867. Dependencies A390, A389, A387 adjacent."""
from fractions import Fraction as Q
from pathlib import Path
from itertools import combinations
import runpy,random
A=runpy.run_path(str(Path(__file__).with_name("t-tool-2026-planar-grid-terminal-closing.py")))
build,place,dot,sub,add,mul=(A[k] for k in ("build","place","dot","minus","plus","scale"))
D=(1,3); rng=random.Random(492)

def audit_global(H):
    S=H["targets"];t=H["t"];s=H["s"];Y=H["Y"]; B=H["stress_sum"]; L=H["leaf"]
    assert H["permanent"].keys()|L.keys()==Y.keys()
    piv={v:(0,0) for v in Y}
    # Literal target endpoint, plus harmless dummy true free layout for power.
    X={u:mul(s,p) for u,p in Y.items()}|S
    work=Q(0)
    for u,v in H["spine"]:
        f=sub(Y[v],Y[u]);assert dot(f,f,D)==1
        piv[u]=add(piv[u],f);piv[v]=sub(piv[v],f)
        work+=dot(f,sub(X[v],X[u]),D)
    for u,v in L.items():
        f=mul(-1,B[u]);assert dot(f,f,D)==1
        piv[u]=add(piv[u],f)
        p=sub(S[v],mul(s,add(Y[u],f)))
        assert 0<p[0]<t/100 and p[1]==0
        work+=dot(f,sub(X[v],X[u]),D)
    assert all(p==(0,0) for p in piv.values())
    assert work/len(H["edges"])>=s-t/100>1+t/2

def audit_cover(H):
    rig=H["permanent"];edge=H["spine"];Y=H["Y"]
    P={v:set() for v in rig}
    for u,v in edge:
        if u in P and v in P:P[u].add(v);P[v].add(u)
    left=set(P);maxblock=0
    while left:
        q=[left.pop()]
        for v in q:
            for u in P[v]:
                if u in left:
                    left.remove(u);q.append(u)
        maxblock=max(maxblock,len(q))
    assert maxblock<=10
    E=H["baseedges"];N=len(Y)
    for _ in range(10):
        W=set(rng.sample(list(Y),rng.randint(1,N-1)))
        beta=sum((u in W)!=(v in W) for u,v in edge)
        assert min(len(W),N-len(W))<=8213*beta*beta
    for _ in range(10):
        S=set(rng.sample(list(H["leaf"]),H["M"]))
        U=S|set(rng.sample(list(rig),rng.randint(0,len(rig))))
        beta=sum((u in U)!=(v in U) for u,v in edge)
        assert H["K"]*beta>=sum(rig.values())-sum(q for v,q in rig.items() if v not in U)+4*len(S)

cases=checks=0
for n,M in ((10,1),(12,1),(20,4),(30,9)):
    H=build(n,M)
    audit_global(H);audit_cover(H)
    T=list(H["targets"])
    mx=sorted(T,key=lambda p:(p[0]*p[0]+p[1]*p[1],p))
    jobs=([],mx[:M],mx[-M:],rng.sample(T,M),rng.sample(T,(M+1)//2))
    for S0 in jobs:
        S=set(S0)
        X,V=place(H,S)
        assert set(V)==set(H["edges"]) and set(X)==H["Y"].keys()|H["targets"].keys()
        for u,p in H["targets"].items():
            if u in S:assert X[u]==p
        Dg={u:0 for u in X}
        for (u,v),z in V.items():
            a=sub(X[v],X[u]); assert dot(a,a,D)==z<1
            Dg[u]+=1;Dg[v]+=1
        assert all(Dg[u]==1 for u in H["targets"]) and max(Dg.values())==3
        assert len({frozenset((u,A["shift"](u,j,1))) for u in X for j in (0,1)
                    if A["shift"](u,j,1) in X})==len(V)
        cases+=1;checks+=len(V)

F=A["batch_flow"];old=A["A0"]["sink_flow"]
for i in range(36):
    n=6+i%5;V=list(range(n))
    E=[(u,v) for u,v in combinations(V,2) if rng.randrange(3)==0]
    d={v:1+rng.randrange(4) for v in rng.sample(V,1+i%4)}
    K=i%5
    w,C=F(V,E,d,K)
    ref,ok,U=old(V,E,d,K)
    assert (w is not None)==ok
    if not ok:
        assert sum(d[v] for v in C)>K*sum((u in C)!=(v in C) for u,v in E)
try:
    A["_projection"]([((1,0),3),((-1,0),1)])
except ValueError:pass
else:raise AssertionError("incompatible two-port straight line accepted")
print("%d exact full planar layouts on 4 planar target/domain families; %d true unit edge checks; 36 independent flow-oracle cross-checks and straight-port control."%(cases,checks))

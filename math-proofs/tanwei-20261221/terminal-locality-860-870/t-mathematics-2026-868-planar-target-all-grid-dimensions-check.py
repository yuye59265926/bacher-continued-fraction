"""Author cold replay #868. Place A391, A390, A389 and A387 beside script."""
from fractions import Fraction as Q
from pathlib import Path
from collections import Counter
import random,runpy
A=runpy.run_path(str(Path(__file__).with_name("t-tool-2026-planar-target-all-grid-dimensions.py")))
build,place,dot,sub,add,mul=(A[k] for k in ("build","place","dot","minus","plus","scale"))
D=A["D"]; rng=random.Random(51)

def check_fibers(d):
    E=d["host_edges"];F=d["fibers"];k=d["k"];n=d["n"]
    I={u:[] for u in F}; C=Counter(F.values());cross={}
    assert len(C)==n**k and max(C.values())<=6*k
    for u,v,c in E:
        if F[u]==F[v]:
            I[u].append(v);I[v].append(u)
        else:
            a,b=F[u],F[v]
            assert sum(abs(x-y) for x,y in zip(a,b,strict=True))==1
            key=frozenset((a,b));cross[key]=cross.get(key,0)+1
    assert len(cross)==k*(n-1)*n**(k-1) and max(cross.values())==1
    waiting=set(F);visited={}
    while waiting:
        u=waiting.pop();q=[u]
        for v in q:
            for w in I[v]:
                if w in waiting:
                    waiting.remove(w);q.append(w)
        assert F[u] not in visited and len(q)==C[F[u]]
        visited[F[u]]=len(q)
    assert len(visited)==len(C)

def audit_full(d):
    t=d["t"];s=d["s"];Y=d["Y"];T=d["targets"];k=d["k"];M=d["M"]
    ex=d["edges"];X={u:mul(s,p) for u,p in Y.items()}|T
    fsum={u:(0,0) for u in Y};work=Q(0)
    for u,v in d["spine"]:
        f=sub(Y[v],Y[u]);assert dot(f,f,D)==1
        fsum[u]=add(fsum[u],f);fsum[v]=sub(fsum[v],f)
        work+=dot(f,sub(X[v],X[u]),D)
    for u,v in d["leaf"].items():
        f=mul(-1,d["stress_sum"][u]);assert dot(f,f,D)==1
        dx=sub(T[v],mul(s,add(Y[u],f)))
        assert 0<dx[0]<t/100 and dx[1]==0
        fsum[u]=add(fsum[u],f)
        work+=dot(f,sub(X[v],X[u]),D)
    assert all(w==(0,0) for w in fsum.values())
    gap=work/len(ex)-1; c=Q(1,128*(8*d["isoperimetric_radius"]+1)**2)
    assert gap>t/2 and gap**k*M*M>c**k
    # Check independently on random literal cuts of J and demanded points.
    E=d["spine"];N=len(Y);Qk=d["subdivided_iso"];per=d["permanent"]
    for _ in range(9):
        U=set(rng.sample(list(Y),rng.randint(1,N-1)))
        beta=sum((u in U)!=(v in U) for u,v in E)
        assert min(len(U),N-len(U))**(k-1)<=Qk**(k-1)*beta**k
        S=set(rng.sample(list(d["leaf"]),M))
        W=S|set(rng.sample(list(per),rng.randint(0,len(per))))
        b=sum((u in W)!=(v in W) for u,v in E)
        assert d["K"]*b>=4*M+sum(per.get(u,0) for u in W)

nlay=0; edges=0
for k,n,M in ((2,2,1),(3,2,4),(3,3,9),(4,2,9),(5,2,16)):
    d=build(k,n,M);check_fibers(d);audit_full(d)
    T=list(d["targets"])
    shift=A["shift"]
    for S0 in ((),T[:M],T[-M:],rng.sample(T,M)):
        S=set(S0)
        y,L=place(d,S)
        X=set(d["Y"])|set(T)
        assert set(y)==X and set(L)==set(d["edges"])
        for u in S:assert y[u]==d["targets"][u] and len(y[u])==2
        G={frozenset((u,shift(u,a,1))) for u in X for a in range(k) if shift(u,a,1) in X}
        assert G=={frozenset(e) for e in L}
        degree=Counter(v for e in L for v in e)
        assert max(degree.values())==3 and all(degree[u]==1 for u in T)
        for (u,v),b in L.items():
            a=sub(y[u],y[v]);assert dot(a,a,D)==b<1
        nlay+=1; edges+=len(L)
try:
    build(3,2,10**7)
except ValueError:pass
else:raise AssertionError("insufficient host size accepted")
print("%d planar layouts, %d exact unit-edge checks; 5 fiber/induced-grid geometries in dimensions 2–5 and size-precondition control."%(nlay,edges))

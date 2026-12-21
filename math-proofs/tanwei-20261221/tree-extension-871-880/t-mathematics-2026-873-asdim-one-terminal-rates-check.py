"""Author cold replay #873; A396, A389, A388 and A387 adjacent."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from collections import deque
import random,runpy
P=Path(__file__)
A=runpy.run_path(str(P.with_name("t-tool-2026-stretched-terminal-obstructions.py")))
B=runpy.run_path(str(P.with_name("t-tool-2026-expansion-terminal-obstruction.py")))
cert=B["laplacian_gap_certificate"]
build,place,cover,dot,sub,plus,mul=(A[k] for k in
    ("build","place","cover_core","dot","sub","plus","scale"))
D=(1,3);rng=random.Random(8041)

def lift(m,seed):
    R=random.Random(seed);V=list(product(range(6),range(m)));E=[]
    for i,j in product(range(3),repeat=2):
        p=list(range(m));R.shuffle(p)
        E.extend(((i,k),(3+j,p[k]),(i+j)%3) for k in range(m))
    return V,E

def verify_cover(d,r,leaves):
    K,Bnd=cover(d,r,leaves)
    E=d["spine"]+([(v,(2,v)) for v in d["stubs"]] if leaves else [])
    G={}
    for a,b in E:G.setdefault(a,[]).append(b);G.setdefault(b,[]).append(a)
    owner={}
    for i,F in enumerate(K):
        for j,U in enumerate(F):
            for v in U:
                assert v not in owner
                owner[v]=(i,j)
    assert owner.keys()==G.keys()
    for v in G:
        w={v};q=deque([(v,0)])
        while q:
            u,j=q.popleft()
            assert owner[u][0]!=owner[v][0] or owner[u][1]==owner[v][1]
            if j<r:
                for z in G[u]:
                    if z not in w:w.add(z);q.append((z,j+1))
    for v in G:
        dist={v:0};q=deque([v])
        while q:
            u=q.popleft()
            for z in G[u]:
                if z not in dist and owner[z]==owner[v]:
                    dist[z]=dist[u]+1;q.append(z)
        assert max(dist.values())<=Bnd
        assert len(dist)==len(K[owner[v][0]][owner[v][1]])

cases=edges=covers=0
for m,loops in ((1,0),(1,1),(2,2),(3,4),(5,7)):
    for j in range(60):
        V,E=lift(m,j)
        if cert(V,[(u,v) for u,v,c in E],Q(1,6))[0]:break
    else:raise AssertionError("small cover not spectrally verified")
    d=build(V,E,loops);M=d["M"];T=d["targets"];X=d["free"];Y=X.copy()
    assert M>0 and d["t"]/2>Q(1,128*101*101*d["q"]**2)
    sig={v:(Q(0),Q(0)) for v in X}
    for u,v in d["spine"]:
        f=sub(X[v],X[u]);assert dot(f,f,D)==1
        sig[u]=plus(sig[u],f);sig[v]=sub(sig[v],f)
    for u,f in d["stubs"].items():
        assert sig[u]==f and dot(f,f,D)==1
        assert sub(T[u],mul(d["s"],sub(X[u],f)))[1]==0
    assert all(sig[u]==(0,0) for u in d["branch"])
    for S in ([],list(T)[:M],list(T)[-M:],rng.sample(list(T),M),rng.sample(list(T),M//2)):
        y,L,_=place(d,S)
        cases+=1;edges+=len(L)
        for u in S:assert y[2,u]==T[u]
        for (u,v),c in L.items():
            z=sub(y[u],y[v]);assert dot(z,z,D)==c<1
    for R in (1,2,3):
        if d["q"]>=6*(R+1):
            verify_cover(d,R,False);verify_cover(d,R,True);covers+=2
print("%d exact stretched planar layouts; %d actual unit edges; %d actual two-family covers, 5 spectral-certified base graphs."%(cases,edges,covers))

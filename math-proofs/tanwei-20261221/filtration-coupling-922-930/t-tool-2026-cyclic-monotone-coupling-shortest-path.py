"""A451: exact finite cyclic monotone-constraint coupling by shortest paths.

Each marginal is iterable (value,mass), normalized w/ positive supports.
Each arrow (u,v,images) prescribes X_v >= g_uv(X_u); images (None for
identity) must be nondecreasing on u's sorted positive support.
Cycles and self-arrows are permitted. No independence is imposed.
"""
from fractions import Fraction as F
from collections import defaultdict
from heapq import heappush,heappop
from bisect import bisect_right

def normal(D):
    d=defaultdict(F)
    for x,p in D:
        x,p=F(x),F(p)
        if p<0:raise ValueError("negative marginal mass")
        d[x]+=p
    if sum(d.values())!=1:raise ValueError("marginal mass not one")
    return tuple((x,p) for x,p in sorted(d.items()) if p)

def quantile(D,p):
    if not p:return ()
    out=[];i=[0]*len(D);d=[row[0][1] for row in D]
    while p:
        a=min(d)
        assert 0<a<=p
        out.append((tuple(row[j][0] for row,j in zip(D,i)),a))
        p-=a
        for j in range(len(D)):
            d[j]-=a
            if p and not d[j]:
                i[j]+=1;d[j]=D[j][i[j]][1]
    return tuple(out)

def cyclic_monotone(marginals,arrows):
    M=tuple(map(normal,marginals));n=len(M)
    if n==0:raise ValueError("need one marginal")
    coord=[None];nodes=[]
    for j,R in enumerate(M):
        nodes.append(tuple(range(len(coord),len(coord)+len(R))))
        coord.extend((j,k) for k in range(len(R)))
    G=[[] for _ in coord]
    def arc(i,j,w,kind,data):
        G[i].append((j,w,kind,data))
    for v,R in enumerate(M):
        for k,(z,p) in enumerate(R):
            hi=nodes[v][k];lo=nodes[v][k-1] if k else 0
            arc(lo,hi,p,'mass',(v,k));arc(hi,lo,F(0),'reverse',(v,k))
    maps={}
    for u,v,f in arrows:
        if not(0<=u<n and 0<=v<n) or (u,v) in maps:
            raise ValueError("invalid or repeated arrow")
        f=tuple(x for x,p in M[u]) if f is None else tuple(map(F,f))
        if len(f)!=len(M[u]) or any(x>y for x,y in zip(f,f[1:])):
            raise ValueError("expected nondecreasing images")
        maps[u,v]=f
        for k,(x,p) in enumerate(M[v]):
            ell=bisect_right(f,x)-1
            a=nodes[u][ell] if ell>=0 else 0
            arc(a,nodes[v][k],F(0),'arrow',(u,v,ell,k))
    Q=[(F(0),0)];dist=[None]*len(coord);dist[0]=F(0)
    prev=[None]*len(coord)
    while Q:
        d,i=heappop(Q)
        if d!=dist[i]:continue
        for j,w,k,data in G[i]:
            a=d+w
            if dist[j] is None or a<dist[j]:
                dist[j]=a;prev[j]=(i,w,k,data)
                heappush(Q,(a,j))
    H=tuple(tuple(dist[i] for i in row) for row in nodes)
    p=min(row[-1] for row in H)
    b=min(row[-1] for row in nodes if dist[row[-1]]==p)
    chain=[]
    while b:
        a,w,k,data=prev[b]
        chain.append((coord[a],coord[b],w,k,data));b=a
    chain=tuple(reversed(chain))
    assert p==sum(c[2] for c in chain)
    W=[]
    for _,_,_,k,data in chain:
        if k=='arrow':
            u,v,k0,k1=data
            if not W:W.append(u)
            assert W[-1]==u;W.append(v)
    if not W:W.append(chain[-1][1][0])

    plus=[];minus=[]
    for R,C in zip(M,H):
        q=F(0);D=[];E=[]
        for (x,m),r in zip(R,C):
            h=min(p,r)-min(p,q);q=r
            assert 0<=h<=m
            if h:D.append((x,h))
            if m-h:E.append((x,m-h))
        plus.append(D);minus.append(E)
    success=quantile(plus,p)
    atoms=success+quantile(minus,1-p)
    images={(u,v):dict(zip((x for x,m in M[u]),g)) for (u,v),g in maps.items()}
    def good(x):
        return all(x[v]>=f[x[u]] for (u,v),f in images.items())
    assert all(good(x) for x,a in success)
    assert sum(a for x,a in atoms if good(x))==p
    return dict(mass=p,cdf=H,threshold_path=chain,walk=tuple(W),
                atoms=atoms,success_atoms=success)

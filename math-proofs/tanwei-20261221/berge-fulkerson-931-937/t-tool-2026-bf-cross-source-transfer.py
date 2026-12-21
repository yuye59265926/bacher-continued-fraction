"""A479: exact transfer-component recombination of two genuine residual covers.
The two inputs must give the same prescribed pair of one-port matching rows.
This tool does not search for either source or claim completeness over sources.
"""
from collections import Counter, deque
from itertools import combinations, product

def edge(u,v):
    return tuple(sorted((u,v)))

def prepare(E,H,x,F,G):
    E=tuple(sorted(E));H=tuple(H)
    if len(H)!=5 or len(set(H))!=5 or not 0<=x<5:
        raise ValueError('pentagon order and chosen port required')
    if len(set(E))!=len(E) or any(u>=v for u,v in E):
        raise ValueError('normalized simple edges')
    if set(Counter(v for e in E for v in e).values())!={3}:
        raise ValueError('cubic graph required')
    hat={edge(H[i-1],H[i]) for i in range(5)}
    if hat!={e for e in E if set(e)<=set(H)}:raise ValueError('induced pentagon')
    L=tuple(e for e in E if e not in hat)
    V={v for e in E for v in e}-set(H)
    F,G=(tuple(tuple(sorted(Q)) for Q in A) for A in (F,G))
    for A in (F,G):
        if len(A)!=6 or Counter(e for Q in A for e in Q)!=dict.fromkeys(L,2):
            raise ValueError('genuine six-cover of the unsealed pole required')
        for i,Q in enumerate(A):
            U={v for e in Q for v in e}
            if len(U)!=2*len(Q) or U-set(H)!=V or (i<2 and U&set(H)!={H[x]}):
                raise ValueError('actual matching rows and common singleton port required')
    if F[:2]!=G[:2]:raise ValueError('first two actual rows must be the same source pair')
    I={v:tuple(i for i,e in enumerate(L) if v in e) for v in V}
    P=tuple(next(i for i,e in enumerate(L) if v in e) for v in H)
    Z,W=(tuple(sum(1<<a for a,Q in enumerate(A[2:]) if e in Q) for e in L) for A in (F,G))
    # Each link uses a genuine vertex and the same residual colour in both sources.
    T=[[] for _ in L]
    for v,J in I.items():
        for a in range(4):
            i,=tuple(k for k in J if Z[k]>>a&1)
            j,=tuple(k for k in J if W[k]>>a&1)
            if i!=j:
                T[i].append((j,v,a));T[j].append((i,v,a))
    root=[-1]*len(L);groups=[]
    for i in range(len(L)):
        if root[i]>=0:continue
        root[i]=i;Q=[i]
        for k in Q:
            for j,v,a in T[k]:
                if root[j]<0:root[j]=i;Q.append(j)
        groups.append(tuple(sorted(Q)))
    cap=(edge(H[(x+1)%5],H[(x+2)%5]),edge(H[(x+3)%5],H[(x+4)%5]))
    near=((x-1)%5,(x+1)%5);far=((x+2)%5,(x+3)%5)
    return dict(H=H,x=x,L=L,E=E,ports=P,near=near,far=far,Z=Z,W=W,
                graph=tuple(map(tuple,T)),root=tuple(root),groups=tuple(groups),
                chosen=tuple(tuple(sorted(Q+cap)) for Q in F[:2]))

def contact(B,i,j):
    """Path of explicit transfer links between ports i,j, or None."""
    P=B['ports'];a,b=P[i],P[j];Q=deque([a]);prev={a:None}
    while Q:
        u=Q.popleft()
        if u==b:
            R=[]
            while prev[u] is not None:
                v,z,k=prev[u];R.append((B['L'][v],B['L'][u],z,k));u=v
            return tuple(reversed(R))
        for v,z,k in B['graph'][u]:
            if v not in prev:prev[v]=u,z,k;Q.append(v)
    return None

def seal(B,source):
    """source is a subset of transfer-component IDs to take from source 1."""
    B0=B['Z'];B1=B['W'];H=B['H'];x=B['x']
    z=tuple((B1 if r in source else B0)[i] for i,r in enumerate(B['root']))
    V=tuple(z[i] for i in B['ports']);u,v=B['near'];a,b=B['far']
    if V[u]^V[v]!=15 or V[a]!=V[b]:return None
    D=dict(zip(B['L'],z))
    D[edge(H[u],H[x])]=15^V[u]
    D[edge(H[x],H[v])]=V[u]
    D[edge(H[a],H[b])]=15^V[a]
    return dict(source=tuple(sorted(source)),port_masks=V,
                six=B['chosen']+tuple(tuple(e for e in B['E'] if D.get(e,0)>>i&1) for i in range(4)))

def search(B):
    """Exact among the declared mixed covers, testing at most 2^4 assignments."""
    X=tuple(sorted({B['root'][j] for i,j in enumerate(B['ports']) if i!=B['x']}))
    for t in product((0,1),repeat=len(X)):
        R=seal(B,{u for u,v in zip(X,t) if v})
        if R is not None:return R
    return None

def routes(L,H,A,a,b):
    """Ordinary two-index Kempe open routes of one actual six-cover.
    The caller must have previously verified A; returns pairs of port indices.
    """
    U={e for e in L if (e in A[a]) != (e in A[b])}
    nbr={}
    for u,v in U:
        nbr.setdefault(u,set()).add(v);nbr.setdefault(v,set()).add(u)
    out=[];seen=set()
    for i,u in enumerate(H):
        if u in seen or u not in nbr:continue
        C=[u];seen.add(u)
        for v in C:
            for w in nbr[v]-seen:seen.add(w);C.append(w)
        P=tuple(j for j,v in enumerate(H) if v in C)
        assert len(P)==2
        out.append(P)
    return tuple(out)

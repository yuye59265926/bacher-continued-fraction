"""A343: two-extra-cell uniform couplings with two tunable connectors.

Standard library, exact rational input and sparse inertia. Internal Laplacian
weights are those of M=mP, NOT joint probabilities P. 'table' converts to P.
"""
from fractions import Fraction as Q
from math import isqrt
from heapq import heapify, heappop, heappush


def f(x):
    if not isinstance(x,(int,str,Q)):
        raise TypeError("use exact rational inputs")
    return Q(x)


def connector_edges(m,eps=None,pairs=None):
    """Return normalized positive edge list; there are exactly 2m+2 edges.

    Node labels 0..m-1 are rows, m..2m-1 columns. Four odd paths:
    two r0-to-c0 and two r1-to-c1. The other two edges are direct.
    """
    if not isinstance(m,int) or m<6:
        raise ValueError("need m>=6")
    eps=Q(1,4*(1+isqrt(m))) if eps is None else f(eps)
    q,r=divmod(m-2,4)
    S=tuple(q+(i<r) for i in range(4)) if pairs is None else tuple(pairs)
    if not 0<eps<1 or len(S)!=4 or any(not isinstance(x,int) or x<1 for x in S) or sum(S)!=m-2:
        raise ValueError("positive epsilon and four positive split lengths required")
    a=(1-eps)/2
    W={(0,m+1):eps,(1,m):eps}
    idx=2
    for k,s in enumerate(S):
        x=k//2
        for _ in range(s):
            W[x,m+idx]=a
            W[idx,m+idx]=1-a
            x=idx
            idx+=1
        W[x,m+k//2]=a
    return W,S,eps


def table(m,eps=None,pairs=None):
    W,S,e=connector_edges(m,eps,pairs)
    out=[[Q(0)]*m for _ in range(m)]
    for (i,j),w in W.items():
        out[i][j-m]=w/m
    return tuple(map(tuple,out))


def sparse_inertia(diagonal,edges):
    """Symmetric exact inertia, no assumed signs and allows zero pivots.

    edges maps unordered endpoint pairs to off-diagonal entries. Output is
    (negative, zero, positive). A leaf-free graph can generate fill-in.
    """
    D=list(map(f,diagonal))
    n=len(D)
    G=[{} for _ in D]
    for (x,y),v in edges.items():
        v=f(v)
        if not 0<=x<n or not 0<=y<n or x==y or y in G[x] or not v:
            raise ValueError("invalid nonzero off-diagonal entry")
        G[x][y]=G[y][x]=v
    H=[(len(G[i]),i) for i in range(n)]
    heapify(H)
    live=[True]*n
    counts=[0,0,0]

    def set_edge(x,y,v):
        if x==y:
            D[x]=v
        elif v:
            G[x][y]=G[y][x]=v
        else:
            G[x].pop(y,None)
            G[y].pop(x,None)

    while H:
        d,x=heappop(H)
        if not live[x] or len(G[x])!=d:
            continue
        z=D[x]
        if z or not d:
            counts[(z>0)-(z<0)+1]+=1
            V=tuple(G[x])
            if z:
                for j,y in enumerate(V):
                    for v in V[j:]:
                        old=D[y] if y==v else G[y].get(v,0)
                        set_edge(y,v,old-G[x][y]*G[x][v]/z)
            for y in V:
                del G[y][x]
                heappush(H,(len(G[y]),y))
            G[x].clear()
            live[x]=False
        else:
            y=min(G[x],key=lambda v:len(G[v]))
            z=G[x][y]
            q=D[y]
            V=tuple(set(G[x])|set(G[y])-{x,y})
            V=tuple(v for v in V if v not in (x,y))
            # inverse of [[0,z],[z,q]] is [[-q/z^2,1/z],[1/z,0]]
            for j,u in enumerate(V):
                a,b=G[x].get(u,0),G[y].get(u,0)
                for v in V[j:]:
                    c,d=G[x].get(v,0),G[y].get(v,0)
                    old=D[u] if u==v else G[u].get(v,0)
                    set_edge(u,v,old+q*a*c/(z*z)-(a*d+b*c)/z)
            for v in V:
                G[v].pop(x,None)
                G[v].pop(y,None)
                heappush(H,(len(G[v]),v))
            G[x].clear()
            G[y].clear()
            live[x]=live[y]=False
            counts[0]+=1
            counts[2]+=1
    assert sum(counts)==n
    return tuple(counts)


def gap_bracket(m,eps=None,pairs=None,bits=28):
    """Exact dyadic enclosure for the real two-step gap of this family."""
    if not isinstance(bits,int) or bits<1:
        raise ValueError("need positive bit count")
    W,_,_=connector_edges(m,eps,pairs)
    E={xy:-w for xy,w in W.items()}
    lo,hi=Q(0),Q(1)
    for _ in range(bits):
        t=(lo+hi)/2
        n0=sparse_inertia((1-t,)*(2*m),E)[0]
        if n0<=1:
            lo=t
        else:
            hi=t
    return lo*(2-lo),hi*(2-hi)


def core_class(P):
    """Label a connected 2m+2 support by its suppressed combinatorial core."""
    P=tuple(tuple(map(f,row)) for row in P)
    m=len(P)
    if (m<2 or any(len(row)!=m or min(row)<0 or sum(row)!=Q(1,m) for row in P)
            or any(sum(col)!=Q(1,m) for col in zip(*P))):
        raise ValueError("uniform square joint table required")
    adj=[set() for i in range(2*m)]
    for i in range(m):
        for j,w in enumerate(P[i]):
            if w:
                adj[i].add(m+j)
                adj[m+j].add(i)
    if sum(map(len,adj))!=4*m+4 or any(len(a)<2 for a in adj):
        raise ValueError("need 2m+2 support and no isolated pair/leaf")
    V={i for i in range(2*m) if len(adj[i])>2}
    E=set()
    S=[]
    for v in sorted(V):
        for w in sorted(adj[v]):
            e=tuple(sorted((v,w)))
            if e in E:
                continue
            E.add(e)
            P=[v,w]
            x,y=v,w
            while y not in V:
                z,=adj[y]-{x}
                E.add(tuple(sorted((y,z))))
                P.append(z)
                x,y=y,z
            if v==y:
                raise ValueError("unexpected loop in connected core")
            S.append(tuple(P))
    if len(E)!=2*m+2:
        raise ValueError("disconnected support")
    if len(V)==2:
        k="four_strand"
    elif len(V)==3:
        k="two_double_one_single"
    elif len(V)==4 and len({tuple(sorted((p[0],p[-1]))) for p in S})==6:
        k="K4"
    elif len(V)==4:
        k="double_necklace"
    else:
        raise ValueError("unexpected core")
    return k,tuple(S)

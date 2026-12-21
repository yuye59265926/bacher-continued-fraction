"""A380: exact sharp examples for the hidden-vertex terminal Helly count.

A rational Gram chart is used for ordinary Euclidean space. A supplied
tree on the k hidden vertices must have maximum degree <= d+1.
"""
from fractions import Fraction as F
from itertools import combinations


def budget(d,k):
    if d<1 or k<0:
        raise ValueError("positive dimension and nonnegative hidden count required")
    return (d-1)*k+2


def ip(a,b,d):
    return ((d+1)*sum(x*y for x,y in zip(a,b))-sum(a)*sum(b))/F(d)


def scaled(x,r):
    return tuple(r*v for v in x)


def plus(x,y):
    return tuple(a+b for a,b in zip(x,y))


def minus(x,y):
    return tuple(a-b for a,b in zip(x,y))


def _inverse(A):
    n=len(A)
    m=[list(map(F,row))+[F(j==i) for j in range(n)] for i,row in enumerate(A)]
    for i in range(n):
        j=next(j for j in range(i,n) if m[j][i])
        m[i],m[j]=m[j],m[i]
        row=m[i]; c=row[i]
        m[i]=row=[x/c for x in row]
        for j in range(n):
            if j!=i and m[j][i]:
                a=m[j][i]; m[j]=[u-a*v for u,v in zip(m[j],row)]
    return tuple(tuple(row[n:]) for row in m)


def build(d,k,hidden_edges, distinct=True):
    """Construct sharp data and witnesses that delete each single terminal.

    distinct=True uses geometric-sequence edge lengths, so all vertices
    have distinct Euclidean locations. Edges need not form an embedding.
    """
    if d<2 or k<1:
        raise ValueError("construction needs d>=2,k>=1")
    es=tuple(hidden_edges)
    if len(es)!=k-1 or any(a==b or not 0<=a<k or not 0<=b<k for a,b in es):
        raise ValueError("not a hidden tree")
    adj=[[] for _ in range(k)]
    for a,b in es:
        adj[a].append(b); adj[b].append(a)
    if any(len(row)>d+1 for row in adj):
        raise ValueError("hidden degree exceeds d+1")
    S=tuple(tuple(F(i==j) for i in range(d)) for j in range(d)) + ((F(-1),)*d,)
    z=(F(0),)*d; P={0:z}; par={0:-1}; color={0:-1}; sign={0:1}; edges=[]
    walk=[0]; terminals=[]
    def attach(a,b,c):
        length=F(1 << len(edges)) if distinct else F(1)
        u=scaled(S[c],sign[a])
        P[b]=plus(P[a],scaled(u,length))
        edges.append((a,b,length,u))
    for a in walk:
        avail=iter(c for c in range(d+1) if c!=color[a])
        for b in adj[a]:
            if b==par[a]:
                continue
            if b in par:
                raise ValueError("not a hidden tree")
            c=next(avail); par[b]=a; color[b]=c; sign[b]=-sign[a]
            attach(a,b,c); walk.append(b)
        for c in avail:
            b=k+len(terminals); terminals.append(b)
            attach(a,b,c)
    if len(walk)!=k:
        raise ValueError("not a connected hidden tree")
    assert len(terminals)==budget(d,k) and len(edges)==d*k+1
    # Rows of the unit length differential, using private hidden coordinates.
    A=[]
    for a,b,l,u in edges:
        r=[F(0)]*(d*k)
        cov=tuple(ip(u,w,d) for w in S[:d])
        for j in range(d):
            r[d*a+j]=-cov[j]
            if b<k:
                r[d*b+j]=cov[j]
        A.append(tuple(r))
    assert all(sum(col)==0 for col in zip(*A))
    inverse=_inverse(A[:-1])
    W=sum(e[2] for e in edges)
    all_delta={}; M=F(0)
    for j,e in enumerate(edges):
        leaf=e[1]
        if leaf<k:
            continue
        rhs=tuple(W-ed[2] if i==j else -ed[2] for i,ed in enumerate(edges))
        out=tuple(sum(v*w for v,w in zip(row,rhs[:-1])) for row in inverse)
        assert all(sum(v*w for v,w in zip(row,out))==r for row,r in zip(A,rhs))
        D={i:out[d*i:d*i+d] for i in range(k)}
        for i,(a,b,l,_) in enumerate(edges):
            if i!=j:
                w=minus(D.get(b,z),D[a])
                M=max(M,ip(w,w,d)/(l*l))
        all_delta[leaf]=D
    P=tuple(P[i] for i in range(len(P)))
    und=[[] for _ in P]
    for a,b,l,_ in edges:
        und[a].append((b,l)); und[b].append((a,l))
    max_pair=F(0)
    for a in terminals:
        stack=[(a,-1,F(0))]
        while stack:
            b,pr,pathlen=stack.pop()
            if b>=k and b>a:
                v=minus(P[a],P[b])
                max_pair=max(max_pair,ip(v,v,d)/(pathlen*pathlen))
            for j,l in und[b]:
                if j!=pr:
                    stack.append((j,b,pathlen+l))
    assert max_pair<1
    step=min(F(1,2),F(1,2)/M,(1-max_pair)/2)
    magnifier=1/(1-step/2)
    return dict(d=d,k=k,edges=tuple(edges),P=P,terminals=tuple(terminals),
                M=M,step=step,scale=magnifier,pair_before=max_pair,shifts=all_delta)


def release(data,leaf):
    """One full strict placement after that leaf is released; rational chart."""
    d,k,step,s=(data[q] for q in ("d","k","step","scale"))
    delta=data["shifts"][leaf]
    X={i:scaled(plus(p,scaled(delta[i],step)) if i<k else p,s)
       for i,p in enumerate(data["P"]) if i!=leaf}
    a,b,l,u=next(e for e in data["edges"] if e[1]==leaf)
    X[b]=plus(X[a],scaled(u,l/2))
    return tuple(X[i] for i in range(len(X)))


def verify(data):
    """Exact full-stress and strict deletion verification."""
    d,k,edges,P,term,s=(data[x] for x in ("d","k","edges","P","terminals","scale"))
    if s<=1 or len(term)!=budget(d,k):
        return False
    stress=[[F(0)]*d for _ in P]; W=0
    for a,b,l,u in edges:
        if l<=0 or ip(u,u,d)!=1 or minus(P[b],P[a])!=scaled(u,l):
            return False
        for j in range(d):
            stress[a][j]-=u[j]; stress[b][j]+=u[j]
        W+=l
    if any(any(row) for row in stress[:k]):
        return False
    if sum(ip(stress[i],scaled(P[i],s),d) for i in term)!=s*W:
        return False
    # Check distances independently using DFS from each terminal.
    und=[[] for _ in P]
    for a,b,l,u in edges:
        und[a].append((b,l)); und[b].append((a,l))
    for i in term:
        stack=[(i,-1,F(0))]
        while stack:
            j,pr,l=stack.pop()
            if j>=k and j>i:
                w=scaled(minus(P[i],P[j]),s)
                if ip(w,w,d)>=l*l:
                    return False
            stack.extend((h,j,l+l0) for h,l0 in und[j] if h!=pr)
        X=release(data,i)
        if any(X[j]!=scaled(P[j],s) for j in term if j!=i):
            return False
        for a,b,l,u in edges:
            w=minus(X[a],X[b])
            if ip(w,w,d)>=l*l:
                return False
    return True

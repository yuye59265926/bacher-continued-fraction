"""A367: exact small-network separator derivative and boundary screening.
Boundary vertices 0..b-1 with 0 ground. Block-local interiors b,b+1,... .
Each block edge (u,v,w) is positive, incident to an interior; pure list contains
positive boundary edges. All supplied edges active. Fraction arithmetic.
"""
from fractions import Fraction as F
from itertools import combinations

def Z(m,n):
    return [[F(0)]*n for _ in range(m)]

def I(n):
    return [[F(i==j) for j in range(n)] for i in range(n)]

def tr(M):
    return [list(x) for x in zip(*M)]

def dot(x,y):
    return sum((a*b for a,b in zip(x,y)),F(0))

def mm(A,B):
    Bt=tr(B)
    return [[dot(x,y) for y in Bt] for x in A]

def add(A,B,s=1):
    return [[u+s*v for u,v in zip(a,b)] for a,b in zip(A,B)]

def inv(A):
    n=len(A)
    M=[list(map(F,r))+I(n)[i] for i,r in enumerate(A)]
    for j in range(n):
        k=next((i for i in range(j,n) if M[i][j]),None)
        if k is None:
            raise ValueError("singular matrix")
        M[j],M[k]=M[k],M[j]
        s=M[j][j];M[j]=[x/s for x in M[j]]
        for i in range(n):
            if i!=j and M[i][j]:
                t=M[i][j];M[i]=[x-t*y for x,y in zip(M[i],M[j])]
    return [r[n:] for r in M]

def kernel(A,n):
    """Column basis for null A; also used to recover rank."""
    M=[list(map(F,r)) for r in A]
    idx=[]
    for j in range(n):
        i=len(idx)
        h=next((k for k in range(i,len(M)) if M[k][j]),None)
        if h is None:
            continue
        M[i],M[h]=M[h],M[i]
        v=M[i][j];M[i]=[x/v for x in M[i]]
        for k in range(len(M)):
            if k!=i and M[k][j]:
                w=M[k][j];M[k]=[x-w*y for x,y in zip(M[k],M[i])]
        idx.append(j)
    B=[]
    for j in range(n):
        if j in idx:
            continue
        z=[F(0)]*n;z[j]=F(1)
        for i,k in enumerate(idx):
            z[k]=-M[i][j]
        B.append(z)
    return tr(B)

def rank(A):
    if not A or not A[0]:
        return 0
    n=len(A[0])
    K=kernel(A,n)
    return n-(len(K[0]) if K else 0)

def _outer(x,y):
    return [[a*b for b in y] for a in x]

def _inc(n,u,v):
    return [F((i==u)-(i==v)) for i in range(n)]

def _block(b,edges):
    n=max(max(u,v) for u,v,w in edges)+1
    if n<=b or any(u==v or min(u,v)<0 or max(u,v)<b or F(w)<=0 for u,v,w in edges):
        raise ValueError("positive non-boundary edges required")
    if len({tuple(sorted((u,v))) for u,v,_ in edges})!=len(edges):
        raise ValueError("simple edges required")
    L=Z(n,n)
    for u,v,w in edges:
        L=add(L,_outer(_inc(n,u,v),_inc(n,u,v)),F(w))
    Di=inv([row[b:] for row in L[b:]])
    Y=mm(Di,[[-v for v in row[1:b]] for row in L[b:]])
    E=Z(1,b-1)+I(b-1)+Y
    cols=[[x-y for x,y in zip(E[u],E[v])] for u,v,w in edges]
    bI=[_inc(n,u,v)[b:] for u,v,w in edges]
    S=Z(b-1,b-1)
    for (_,_,w),z in zip(edges,cols):
        S=add(S,_outer(z,z),F(w))
    return S,cols,mm(mm(bI,Di),tr(bI))

def response(boundary,blocks,pure=()):
    """Exact DW_i/Dell_j holding pure edge targets fixed. Positive active sets only."""
    b=boundary
    blocks=tuple(tuple(x) for x in blocks)
    pure=tuple(pure)
    if b<2 or not blocks or any(not e for e in blocks):
        raise ValueError("need finite blocks and at least 2 boundary vertices")
    if any(u==v or min(u,v)<0 or max(u,v)>=b or F(w)<=0 for u,v,w in pure):
        raise ValueError("bad pure boundary edge")
    if len({tuple(sorted((u,v))) for u,v,_ in pure})!=len(pure):
        raise ValueError("pure edges must be distinct")
    S=Z(b-1,b-1)
    raw=[]
    Rs=[]
    for E in blocks:
        s,r,g=_block(b,E)
        S=add(S,s);Rs.extend(r);raw.append((r,g))
    Pcols=[]
    for u,v,w in pure:
        r=_inc(b,u,v)[1:]
        S=add(S,_outer(r,r),F(w));Pcols.append(r)
    X=inv(S)
    rows=[(i,j) for i in range(b-1) for j in range(i,b-1)]
    q=len(rows)
    basis=[]
    for i,j in rows:
        M=Z(b-1,b-1); M[i][j]=M[j][i]=1
        basis.append(M)
    XM=[mm(X,M) for M in basis]
    J=[[sum(A[i][j]*B[j][i] for i in range(b-1) for j in range(b-1))
        for B in XM] for A in XM]
    phi=lambda r:[r[i]*r[j] for i,j in rows]
    C=tr([phi(r) for r in Rs])
    if Pcols:
        B=tr([phi(r) for r in Pcols])
        free=kernel(mm(tr(B),J),q)
    else:
        free=I(q)
    Q=Z(len(Rs),len(Rs))
    intervals=[]
    idx=0
    for h,g in raw:
        V=mm(mm(h,X),tr(h))
        P=[[x*x+2*x*y for x,y in zip(a,c)] for a,c in zip(g,V)]
        U=inv(P)
        H=len(U);intervals.append((idx,idx+H))
        for i in range(H):
            Q[idx+i][idx:idx+H]=U[i]
        idx+=H
    jac=[[-x for x in row] for row in Q]
    f=len(free[0]) if free else 0
    if f:
        Jf=mm(mm(tr(free),J),free)
        Ji=inv(Jf)
        L=mm(mm(mm(Ji,tr(free)),J),C)
        QL=mm(Q,tr(L))
        Cinv=inv(add(Ji,mm(L,QL)))
        jac=add(jac,mm(mm(QL,Cinv),tr(QL)))
    return dict(jacobian=jac,ranges=intervals,free_port_rank=f,X=X)

def duplicated_subdivisions(boundary,active=0):
    """Two independent subdivision blocks of the boundary complete graph."""
    P=list(combinations(range(boundary),2))
    if not 0<=active<=len(P):
        raise ValueError("bad active count")
    X=[]
    for v in (1,2):
        X.append([(s,boundary+i,F(v+i,3+i)) for i,(s,t) in enumerate(P)]
                 +[(t,boundary+i,F(2*v+i,5+i)) for i,(s,t) in enumerate(P)])
    pure=[(u,v,F(1+i,3+i)) for i,(u,v) in enumerate(P[:active])]
    return X,pure

if __name__=="__main__":
    for s in (0,2,6):
        E,B=duplicated_subdivisions(4,s)
        C=response(4,E,B)
        m=len(E[0])
        print("active",s,"cross rank",rank([r[m:] for r in C["jacobian"][:m]]))

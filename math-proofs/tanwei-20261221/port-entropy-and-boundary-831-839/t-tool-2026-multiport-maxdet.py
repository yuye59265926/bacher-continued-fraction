"""A356: exact multiport inverse-ER certificates. Boundary vertices 0..b-1,
ground 0; block interiors are independent. Inputs are rational. A block is
(n, edges), each edge (u,v,target_ER,conductance). KKT verifies a candidate,
not an automatic max-det optimizer. Domain certificates verify given
strict Euclidean extensions or unbounded nonnegative directions.
Requires A353 t-tool-2026-parallel-port-fits.py in the same directory.
"""
from fractions import Fraction as F
from pathlib import Path
from functools import lru_cache
import runpy

@lru_cache(maxsize=1)
def inv():
    return runpy.run_path(str(Path(__file__).with_name("t-tool-2026-parallel-port-fits.py")))["inverse"]

def _edges(b,n,edges):
    if not(2<=b<=n): raise ValueError("requires 2<=b<=n")
    E=tuple((i,j,F(l),F(w)) for i,j,l,w in edges)
    keys=set()
    for i,j,l,w in E:
        k=tuple(sorted((i,j)))
        if not(0<=i<n and 0<=j<n and i!=j) or l<=0 or w<0 or k in keys:
            raise ValueError("invalid simple weighted block")
        keys.add(k)
    return E

def _quad(X,a):
    return sum(u*v*X[i][j] for i,u in enumerate(a) for j,v in enumerate(a))

def _pd(X,d):
    X=tuple(tuple(F(x) for x in row) for row in X)
    if len(X)!=d or any(len(row)!=d for row in X) or any(
            X[i][j]!=X[j][i] for i in range(d) for j in range(d)):
        raise ValueError("non-symmetric or wrong covariance shape")
    A=X
    while A:
        p=A[0][0]
        if p<=0: raise ValueError("not SPD")
        A=tuple(tuple(A[i][j]-A[i][0]*A[0][j]/p for j in range(1,len(A)))
                 for i in range(1,len(A)))
    return X

def _identity(b):
    return [tuple(F(i==j) for j in range(1,b)) for i in range(b)]

def _parts(b,n,E,anchor_only=False):
    L=[[F(0) for _ in range(n)] for _ in range(n)]
    N=[set() for _ in range(n)]
    for i,j,l,w in E:
        L[i][i]+=w; L[j][j]+=w; L[i][j]-=w; L[j][i]-=w
        if w: N[i].add(j); N[j].add(i)
    R=list(range(1,b))
    if anchor_only:
        seen=set(range(b)); todo=list(seen)
        while todo:
            A=N[todo.pop()]-seen; seen.update(A); todo.extend(A)
        I=sorted(seen-set(range(b)))
    else:
        I=list(range(b,n))
    C=inv()([[L[i][j] for j in I] for i in I])
    H=[[-sum(C[i][k]*L[j][r] for k,j in enumerate(I)) for r in R]
       for i in range(len(I))]
    S=tuple(tuple(L[r][s]+sum(L[r][j]*H[k][l] for k,j in enumerate(I))
                  for l,s in enumerate(R)) for r in R)
    return C,H,S

def certificate(b,blocks):
    data=[]; S=[[F(0) for _ in range(b-1)] for _ in range(b-1)]
    boundary=set()
    for n,edges in blocks:
        E=_edges(b,n,edges)
        for i,j,_,_ in E:
            if i<b and j<b:
                k=tuple(sorted((i,j)))
                if k in boundary: raise ValueError("duplicates across blocks")
                boundary.add(k)
        C,H,V=_parts(b,n,E)
        for i in range(b-1):
            for j in range(b-1): S[i][j]+=V[i][j]
        data.append((n,E,C,H,V))
    if not data: raise ValueError("no blocks")
    X=_pd(inv()(S),b-1)
    out=[]; obs=[]; off=b; margins=[]
    for n,E,C,H,V in data:
        coeff=_identity(b)+H
        mp=lambda i:i if i<b else off+i-b
        def c(i,j): return C[i-b][j-b] if min(i,j)>=b else F(0)
        rr=[]
        for i,j,l,w in E:
            q=_quad(X,[a-z for a,z in zip(coeff[i],coeff[j])])+c(i,i)+c(j,j)-2*c(i,j)
            if (w>0 and q!=l) or (w==0 and q>l):
                raise ValueError(("edge KKT mismatch",mp(i),mp(j),q,l,w))
            rr.append(q); out.append((mp(i),mp(j),l,w))
        off+=n-b; obs.extend(rr); margins.append((C,V))
    return {"covariance":X,"schur":tuple(map(tuple,S)),"nodes":off,"edges":tuple(out),
            "predictions":tuple(obs),"parts":tuple(margins),
            "strict":all(w>0 for i,j,l,w in out)}

def strict_extension(b,n,targets,X,interior_coefficients):
    X=_pd(X,b-1)
    E=_edges(b,n,[(i,j,l,0) for i,j,l in targets])
    P=_identity(b)+[tuple(map(F,p)) for p in interior_coefficients]
    if len(P)!=n or any(len(p)!=b-1 for p in P): raise ValueError("bad extension")
    slack=tuple(l-_quad(X,[u-v for u,v in zip(P[i],P[j])]) for i,j,l,_ in E)
    ok=all(s>0 if max(i,j)>=b else s>=0 for (i,j,_,_),s in zip(E,slack))
    return {"certified_finite":ok,"slack":slack}

def recession(b,n,targets,X,direction):
    X=_pd(X,b-1); targets=list(targets); direction=list(direction)
    if len(direction)!=len(targets): raise ValueError("wrong direction size")
    E=_edges(b,n,[(i,j,l,w) for (i,j,l),w in zip(targets,direction)])
    _,_,S=_parts(b,n,E,anchor_only=True)
    gain=sum(X[i][j]*s for i,row in enumerate(S) for j,s in enumerate(row))-sum(l*w for i,j,l,w in E)
    internal=any(max(i,j)>=b and w>0 for i,j,l,w in E)
    return {"certified_infinite":gain>0 or gain==0 and internal,"slope":gain,
            "interior_rank_positive":internal}

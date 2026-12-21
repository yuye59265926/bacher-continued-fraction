"""Exact rank/nullity scheduling over interval times (A446).

A fresh accumulator factory must return an object with add(i)->bool.
add accepts a new element iff it increases rank and leaves a basis state.
This must be a matroid, not an arbitrary independence system.
Graphic and rational-column accumulators are supplied.
"""
from fractions import Fraction as F
from collections import defaultdict

class Forest:
    def __init__(self,n,edges):
        self.p=list(range(n));self.w=[1]*n;self.edges=edges
    def root(self,v):
        while self.p[v]!=v:
            self.p[v]=self.p[self.p[v]]
            v=self.p[v]
        return v
    def add(self,i):
        a,b=map(self.root,self.edges[i])
        if a==b:return False
        if self.w[a]<self.w[b]:a,b=b,a
        self.p[b]=a;self.w[a]+=self.w[b]
        return True

class Columns:
    def __init__(self,C):
        self.C=C;self.rows={}
    def add(self,i):
        v=list(self.C[i])
        for j in sorted(self.rows):
            if v[j]:
                a=v[j];u=self.rows[j]
                v=[b-a*d for b,d in zip(v,u)]
        j=next((j for j,b in enumerate(v) if b),None)
        if j is None:return False
        a=v[j];self.rows[j]=tuple(b/a for b in v)
        return True

def rank_schedule(lower,upper,factory):
    """Return optimal clocks and exact profiles at all breakpoints.

    profiles rows: (time, greatest rank, unconditional minimum nullity,
                    minimum nullity subject to simultaneous greatest rank,
                    extra nullity paid for greatest rank).
    A basis T meeting both endpoint optima is detected by common=True.
    """
    L,U=tuple(map(F,lower)),tuple(map(F,upper))
    n=len(L)
    if len(U)!=n or any(a>b for a,b in zip(L,U)):
        raise ValueError("nonempty element windows required")
    left=sorted(range(n),key=lambda i:(L[i],U[i],i))
    right=sorted(range(n),key=lambda i:(U[i],i))
    a,b=factory(),factory()
    T=tuple(i for i in left if a.add(i))
    R=tuple(i for i in right if b.add(i))
    if len(T)!=len(R):raise ValueError("inconsistent rank factory")
    chosen=set(T)
    actual=tuple(L[i] if i in chosen else U[i] for i in range(n))
    il,ir,bt,e=defaultdict(int),defaultdict(int),defaultdict(int),defaultdict(int)
    for i in T:il[L[i]]+=1;bt[U[i]]+=1
    for i in R:ir[U[i]]+=1
    for t in U:e[t]+=1
    q=r=s=m=0
    rows=[]
    for t in sorted(set(L)|set(U)):
        q+=il[t];r+=ir[t];s+=bt[t];m+=e[t]
        rows.append((t,q,m-r,m-s,r-s))
    assert all(0<=d for t,q,a,b,d in rows)
    score=sum(U[i] for i in T)-sum(U[i] for i in R)
    return dict(basis=T,other_basis=R,clocks=actual,profiles=tuple(rows),
                common=all(d==0 for t,q,a,b,d in rows),area=score)

def graph_schedule(n,edges,L,U,vertex_times=None):
    """Optional fixed vertex clocks; returned raw gates stay in their box."""
    E=tuple(tuple(e) for e in edges);L,U=tuple(map(F,L)),tuple(map(F,U))
    if len(E)!=len(L) or len(L)!=len(U) or any(a>b for a,b in zip(L,U)):
        raise ValueError("wrong graph gate box")
    if n<0 or any(not(0<=a<n and 0<=b<n) for a,b in E):
        raise ValueError("invalid graph edge")
    if vertex_times is not None:
        v=tuple(map(F,vertex_times))
        if len(v)!=n:raise ValueError("wrong fixed clock count")
        lo=tuple(max(t,v[a],v[b]) for t,(a,b) in zip(L,E))
        hi=tuple(max(t,v[a],v[b]) for t,(a,b) in zip(U,E))
    else:lo,hi=L,U
    Z=rank_schedule(lo,hi,lambda:Forest(n,E))
    T=set(Z['basis']);Z['raw_gates']=tuple(L[i] if i in T else U[i]
                                         for i in range(len(E)))
    if vertex_times is not None:
        V=sorted(v);j=0;out=[]
        for t,r,_,_,_ in Z['profiles']:
            while j<n and V[j]<=t:j+=1
            out.append((t,j-r))
        Z['beta0_at_edge_events']=tuple(out)
    return Z

def column_schedule(columns,L,U):
    """One rational boundary vector per element (its columns)."""
    C=tuple(tuple(map(F,c)) for c in columns)
    if C and any(len(c)!=len(C[0]) for c in C):raise ValueError("ragged columns")
    L,U=tuple(L),tuple(U)
    if len(C)!=len(L) or len(L)!=len(U):raise ValueError("wrong column boxes")
    return rank_schedule(L,U,lambda:Columns(C))

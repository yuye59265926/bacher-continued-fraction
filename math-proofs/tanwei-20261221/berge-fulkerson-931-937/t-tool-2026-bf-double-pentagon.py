"""A490: two disjoint pentagons and exactly two joining edges.
Rank certificates need only A489 (standard library, same directory).
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations,product
from pathlib import Path
from runpy import run_path

A=run_path(str(Path(__file__).with_name('t-tool-2026-bf-two-cap-theta.py')))
M=A['MASKS']

def edge(a,b):
    assert a!=b
    return (min(a,b),max(a,b))

def add_slots(U,d,a,b):
    """d is 1 or 2; first connector at rim index0, the second at d."""
    V=iter(U)
    return tuple(a if i==0 else b if i==d else next(V) for i in range(5))

@lru_cache(None)
def rim(Q):
    """Explicit actual edge masks in cyclic order, or None."""
    for a in M:
        x=a;W=[]
        for z in Q:
            if x&z:break
            x=63^x^z;W.append(x)
        else:
            if x==a:return tuple(W)
    return None

@lru_cache(None)
def extensions(U,d):
    """Connector-pair to its actual cap rim. Parity fixes b from a."""
    x=63^U[0]^U[1]^U[2]
    A0={}
    for a in M:
        b=x^a
        if b not in M:continue
        Q=add_slots(U,d,a,b);R=rim(Q)
        if R is not None:A0[a,b]=R
    return A0

def region(F,d,e):
    U,V=F[:3],F[3:]
    L=extensions(U,d);R=extensions(V,e)
    common=tuple(sorted(set(L)&set(R)))
    return L,R,common

def signature(F):
    assert len(F)==6
    return tuple(sorted(sum(1<<i for i,x in enumerate(F) if x>>j&1) for j in range(6)))

class Ranks:
    def __init__(self,d,e,Z=None):
        if d not in (1,2) or e not in (1,2):raise ValueError('rim connector distances')
        self.d,self.e=d,e
        self.Z=A['Sieve']() if Z is None else Z
        self.faces=tuple(region(A['columns'](F),d,e) for F in self.Z.S)
        N=sum(1<<j for j,(a,b,r) in enumerate(self.faces) if not r)
        rank=[0 if r else None for a,b,r in self.faces];sizes=[N.bit_count()]
        k=0
        while True:
            R=sum(1<<j for j in self.Z.visit(N)
                  if all(any(not(o&~N) for o in L) for L in self.Z.one[j]))
            if N==R:break
            k+=1
            for j in self.Z.visit(N^R):rank[j]=k
            N=R;sizes.append(N.bit_count())
        self.rank,self.sizes=tuple(rank),tuple(sizes)
        self.fixed=tuple(self.Z.S[j] for j in self.Z.visit(N))
        self.half_ranks=Counter(rank[j] for j,(a,b,r) in enumerate(self.faces) if a or b)
        assert None not in self.half_ranks
    def get(self,F):
        return self.rank[self.Z.j[signature(F)]]

def collar_graph(E,H,K):
    E=tuple(sorted(edge(*v) for v in E))
    assert len(set(E))==len(E) and set(Counter(v for e in E for v in e).values())=={3}
    H,K=tuple(H),tuple(K)
    assert len(H)==len(K)==5 and len(set(H+K))==10
    for U in (H,K):
        assert {f for f in E if set(f)<=set(U)}=={edge(U[i],U[(i+1)%5]) for i in range(5)}
    C=tuple(sorted((u,v) for u in H for v in K if edge(u,v) in set(E)))
    assert len(C)==2 and len({u for f in C for u in f})==4
    def chart(U,x,y):
        j=U.index(x)
        if (U.index(y)-j)%5>2:U=U[::-1];j=U.index(x)
        return U[j:]+U[:j]
    H=chart(H,C[0][0],C[1][0]);K=chart(K,C[0][1],C[1][1])
    d=H.index(C[1][0]);e=K.index(C[1][1])
    P=tuple(U[i] for U,j in ((H,d),(K,e)) for i in range(5) if i not in (0,j))
    L=tuple(f for f in E if not set(f)<=set(H+K))
    S=tuple(next(i for i,f in enumerate(L) if v in f) for v in P)
    assert len(set(S))==6
    return dict(E=E,H=H,K=K,L=L,ports=P,legs=S,link=tuple(edge(*f) for f in C),d=d,e=e)

def check_partial(B,F):
    if len(F)!=len(B['L']) or any(z not in M for z in F):raise ValueError('each outside edge needs two colours')
    C={}
    for (a,b),z in zip(B['L'],F):
        C.setdefault(a,[]).append(z);C.setdefault(b,[]).append(z)
    for v,L in C.items():
        if v in B['ports']:
            assert len(L)==1
        else:
            assert len(L)==3 and sum(L)==(L[0]|L[1]|L[2])==63
    assert signature(tuple(F[j] for j in B['legs'])) in B['book'].Z.j

def real_moves(B,F):
    """Yield actual paths, ordered lexically by starting terminal and hue pair."""
    P=B['ports'];L=B['L'];N={v:[] for v in set(u for f in L for u in f)}
    for a,b in combinations(range(6),2):
        p=(1<<a)|(1<<b)
        for W in N.values():W.clear()
        for j,((u,v),z) in enumerate(zip(L,F)):
            if (z&p).bit_count()==1:
                N[u].append((v,j));N[v].append((u,j))
        used=set()
        for i,u in enumerate(P):
            if i in used or not N[u]:continue
            w=u;last=-1;D=[]
            while True:
                (v,k),=tuple((v,k) for v,k in N[w] if k!=last)
                D.append(k);w=v;last=k
                if w in P:break
            j=P.index(w);used.update((i,j))
            yield p,(i,j),tuple(D)

def repair(B,source,book=None):
    """source: physical edge -> two-bit mask, e.g. either hat-complement
    cover. Only outside edges are read. Does not require a fixed route.
    """
    B=dict(B)
    d,e=B['d'],B['e'];Z=Ranks(d,e) if book is None else book
    assert (Z.d,Z.e)==(d,e)
    B['book']=Z
    F=tuple(source[j] for j in B['L']);check_partial(B,F)
    J=B['legs'];Q=tuple(F[j] for j in J);begin=Z.get(Q)
    if begin is None:return dict(status='rank_unavailable',boundary=Q)
    O=[];trail=[begin]
    while trail[-1]!=0:
        r=trail[-1];Q=tuple(F[j] for j in J)
        for p,(i,j),E in real_moves(B,F):
            W=list(Q);W[i]^=p;W[j]^=p
            k=Z.get(W)
            if k is not None and k<r:
                V=list(F)
                for v in E:V[v]^=p
                F=tuple(V);check_partial(B,F)
                trail.append(k);O.append((p,tuple(B['L'][v] for v in E)))
                break
        else:raise AssertionError('realized pairing must contain a rank-lowering path')
    Q=tuple(F[j] for j in J)
    L,R,K=region(Q,d,e)
    assert K
    xy=K[0]
    V=dict(zip(B['L'],F))
    V.update(zip(B['link'],xy))
    for C,z in ((B['H'],L[xy]),(B['K'],R[xy])):
        V.update((edge(C[i],C[(i+1)%5]),z[i]) for i in range(5))
    assert set(V)==set(B['E'])
    F6=tuple(tuple(j for j in B['E'] if V[j]>>a&1) for a in range(6))
    assert all(len(S)*3==len(B['E']) and len({u for f in S for u in f})==2*len(S) for S in F6)
    return dict(status='cap',ranks=tuple(trail),moves=tuple(O),six=F6,boundary=Q)

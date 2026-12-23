"""A492: physical eight-pole route and fixed-terminal BF completion verifier.
Standard-library only; small exact instances, not a scalable search promise.
E is a tuple of undirected edges, mask k holds two of the six bits 0..5.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations,product

PALETTES=tuple(combinations(range(6),2))

def validate(E,W,terminals):
    assert len(E)==len(W)
    assert len({tuple(sorted(e)) for e in E})==len(E)
    N=defaultdict(list)
    for k,((u,v),m) in enumerate(zip(E,W)):
        assert u!=v and 0<=m<64 and m.bit_count()==2
        N[u].append((v,k));N[v].append((u,k))
    assert set(terminals)<=set(N)
    for u,H in N.items():
        assert len(H)==(1 if u in terminals else 3)
        if u not in terminals:
            a,b,c=(W[k] for v,k in H)
            assert (a|b|c)==63
    return N

def trace(E,W,groups):
    """All 15 actual active components, with ordered vertices and physical edge IDs."""
    bank={u:i for i,B in enumerate(groups) for u in B}
    assert len(bank)==sum(len(B) for B in groups)
    G=validate(E,W,bank)
    out={}
    for a,b in PALETTES:
        q=(1<<a)|(1<<b)
        N={u:tuple((v,k) for v,k in H if (W[k]&q).bit_count()==1) for u,H in G.items()}
        seen=set();P=[];K=[]
        def walk(x):
            U=[x];L=[];p=-1;u=x
            while nxt:=tuple((v,k) for v,k in N[u] if k!=p):
                assert len(nxt)==1
                v,k=nxt[0]
                assert k not in seen
                seen.add(k);L.append(k);U.append(v);p,u=k,v
                if u==x:break
            return tuple(U),tuple(L)
        for u in bank:
            if N[u] and N[u][0][1] not in seen:P.append(walk(u))
        for k,(u,v) in enumerate(E):
            if (W[k]&q).bit_count()!=1 or k in seen:continue
            # For a residual cycle, pick its first edge and close the walk manually.
            seen.add(k);V=[u,v];Q=[k];p=k;t=v
            while t!=u:
                (s,j),=tuple((s,j) for s,j in N[t] if j!=p)
                assert j not in seen
                seen.add(j);Q.append(j);V.append(s);p,t=j,s
            K.append((tuple(V),tuple(Q)))
        X=tuple((V,L) for V,L in P if bank[V[0]]!=bank[V[-1]])
        out[(a,b)]=dict(paths=tuple(P),cycles=tuple(K),cross=X)
    return out

def fixed_completions(E,labelled_leaves):
    """Exact finite list (small graph): edge masks on the labelled leaves fixed.
    Returns per-hue matching option lists and all compatible six-tuples as masks.
    """
    B=dict(labelled_leaves);T=set(B);assert all(m.bit_count()==2 and 0<m<64 for m in B.values())
    J=defaultdict(list)
    for k,(u,v) in enumerate(E):J[u].append((v,k));J[v].append((u,k))
    assert T=={u for u,H in J.items() if len(H)==1}
    V=tuple(sorted(set(J)-T));P={v:i for i,v in enumerate(V)}
    assert all(len(J[u])==3 for u in V)
    assert all(J[v][0][0] in P for v in B)
    M={v:tuple((w,k) for w,k in J[v] if w in P) for v in V}
    internal=sum(1<<k for k,(u,v) in enumerate(E) if u in P and v in P)
    @lru_cache(None)
    def match(S):
        if not S:return (0,)
        z=S&-S;u=V[z.bit_length()-1]
        return tuple(U|1<<k for v,k in M[u] if S>>P[v]&1
                    for U in match(S^z^(1<<P[v])))
    D=[]
    for i in range(6):
        taken=[J[v][0][0] for v,m in B.items() if m>>i&1]
        if len(set(taken))<len(taken):D.append(());continue
        D.append(match(((1<<len(V))-1)^sum(1<<P[v] for v in taken)))
    O=[]
    boundary={J[v][0][1]:m for v,m in B.items()}
    order=tuple(sorted(range(6),key=lambda i:len(D[i])))
    def search(F,once,twice):
        if len(F)==6:
            if twice!=internal:return
            C=dict(zip(order,F))
            O.append(tuple(boundary[k] if k in boundary else sum(1<<i for i in C if C[i]>>k&1)
                           for k in range(len(E))))
            return
        for b in D[order[len(F)]]:
            if not b&twice:search(F+(b,),once|b,twice|(once&b))
    search((),0,0)
    return tuple(D),tuple(O)

def crosscount(T):
    return sum(len(R['cross']) for R in T.values())

def flip(W,ab,J):
    X=list(W);m=sum(1<<i for i in ab)
    for j in J:X[j]^=m
    return tuple(X)

def shared_support(E,W,groups,S,T,J):
    """Check common physical component; return exact per-palette cross increments.
    Includes a real rerouting check, not a claim about forceability of J.
    """
    assert not set(S)&set(T) and len(S)==len(T)==2
    S=tuple(sorted(S));T=tuple(sorted(T));J=frozenset(J)
    R=trace(E,W,groups)
    assert all(any(frozenset(Q)==J for _,Q in R[p]['paths']+R[p]['cycles']) for p in (S,T))
    masks=W,flip(W,S,J),flip(W,T,J),flip(flip(W,S,J),T,J)
    tables=tuple(trace(E,Y,groups) for Y in masks)
    C=tuple(crosscount(v) for v in tables)
    rows={p:tuple(len(U[p]['cross']) for U in tables) for p in PALETTES}
    assert C[0]+C[3]==C[1]+C[2]
    return C,rows,masks

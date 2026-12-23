"""A491: one-port product of route-coherent states, and real bank linkage.
Standard library; A490 -> A489 in the same directory for valid hat masks.
Abstract profiles and physically realized paths are different return objects.
"""
from collections import deque
from functools import lru_cache
from itertools import combinations,product
from pathlib import Path
from runpy import run_path
R=run_path(str(Path(__file__).with_name('t-tool-2026-bf-double-pentagon.py')))
A=R['A']
PAIRS=tuple(combinations(range(6),2))
POS={v:i for i,v in enumerate(PAIRS)}
EQ={i:tuple(j for j,q in enumerate(PAIRS) if j==i or not set(q)&set(p)) for i,p in enumerate(PAIRS)}

def boundary_rows(n):
    W=tuple(x for x in range(1<<n) if x.bit_count()%2==n%2)
    top=(1<<n)-1;out=[]
    def dfs(F,U,V,j):
        if len(F)==6:
            if V==top:out.append(F)
            return
        for k in range(j,len(W)):
            m=W[k]
            if not m&V:dfs(F+(m,),U|m,V|(U&m),k)
    dfs((),0,0,0)
    return tuple(out)

def columns(F,n):
    return tuple(sum(1<<i for i,b in enumerate(F) if b>>j&1) for j in range(n))

F5=boundary_rows(5)
TYPES={F:A['captype'](columns(F,5)) for F in F5}

@lru_cache(None)
def normalize(F):
    p=tuple(sorted(range(6),key=lambda i:(F[i],i)))
    return tuple(F[j] for j in p),p

@lru_cache(None)
def pmap(p):
    """new index -> old index on colour labels, and induced colour pairs."""
    return tuple(POS[tuple(sorted((p[a],p[b])))] for a,b in PAIRS)

def relabel(F,L,p):
    return tuple(F[j] for j in p),tuple(L[j] for j in pmap(p))

def raw_switch(F,i,k):
    a,b=PAIRS[i];V=list(F);V[a]^=k;V[b]^=k
    return tuple(V)

@lru_cache(None)
def transition(F,i,k):
    return normalize(raw_switch(F,i,k))

def closed5(menu):
    """Joint route tables; preserve the whole same/disjoint profile, not
    independent existential child routes for each demanded colour pair.
    """
    menu=frozenset(menu)
    S={}
    for F in F5:
        if TYPES[F] not in menu:continue
        V=tuple(tuple(tuple(sorted(L)) for L in A['blocks'](F[a]^F[b])
                      if all(TYPES[transition(F,i,k)[0]] in menu for k in L))
                for i,(a,b) in enumerate(PAIRS))
        S[F]=tuple(product(*V))
    counts=[sum(map(len,S.values()))]
    while True:
        I={(F,i):{tuple(L[j] for j in W) for L in P}
           for F,P in S.items() if P for i,W in EQ.items()}
        out={}
        for F,P in S.items():
            def good(L):
                for i,Q in enumerate(L):
                    for k in Q:
                        G,p=transition(F,i,k);t=pmap(p)
                        j=t.index(i)
                        if tuple(L[t[h]] for h in EQ[j]) not in I.get((G,j),()):return False
                return True
            out[F]=tuple(L for L in P if good(L))
        z=sum(map(len,out.values()))
        if z==counts[-1]:return out,tuple(counts)
        counts.append(z);S=out

def one_successor(F,L,i,k,table):
    """For a coherent profile, find a successor in the same colour names."""
    assert k in L[i]
    G,p=transition(F,i,k);q=pmap(p);j=q.index(i)
    for Y in table[G]:
        if all(Y[t]==L[q[t]] for t in EQ[j]):
            inv=tuple(p.index(a) for a in range(6))
            return relabel(G,Y,inv)
    raise ValueError('provided profile is not closed under this move')

def real_cap_profile(F):
    """Physical 5-cycle with connector leg0, other terminals 1..4."""
    B=columns(F,5);C=R['rim'](B)
    if C is None:return None
    E=tuple((i,(i+1)%5) for i in range(5))+tuple((i,5+i) for i in range(5))
    V=[]
    for a,b in PAIRS:
        m=(1<<a)|(1<<b);N=[[] for _ in range(10)]
        for (u,v),z in zip(E,C+B):
            if (z&m).bit_count()==1:N[u].append(v);N[v].append(u)
        used=set();H=[]
        for j in range(5,10):
            if not N[j] or j in used:continue
            p=-1;u=j
            while True:
                v,=tuple(w for w in N[u] if w!=p)
                p,u=u,v
                if u>=5:break
            used.update((j,u));H.append((1<<(j-5))|(1<<(u-5)))
        V.append(tuple(sorted(H)))
    return tuple(V)

def cap_family():
    return {F:(V,) for F in F5 if (V:=real_cap_profile(F)) is not None}

def connector(F):
    return sum(1<<i for i,m in enumerate(F) if m&1)

def align(F,L,x):
    y=connector(F)
    P={}
    for b in (True,False):
        left=[i for i in range(6) if bool(x>>i&1)==b]
        right=[i for i in range(6) if bool(y>>i&1)==b]
        P.update(zip(left,right))
    return relabel(F,L,tuple(P[i] for i in range(6)))

def splice(F,L,G,R):
    """Formal outer profile obtained by one virtual join; no graph claimed."""
    assert connector(F)==connector(G)
    E=tuple((x>>1)|((y>>1)<<4) for x,y in zip(F,G))
    S=[]
    for H,K in zip(L,R):
        A0=tuple(t for t in H if t&1);B0=tuple(t for t in K if t&1)
        assert len(A0)==len(B0)<=1
        X=tuple(t>>1 for t in H if not t&1)+tuple((t>>1)<<4 for t in K if not t&1)
        if A0:X+=((A0[0]>>1)|((B0[0]>>1)<<4),)
        S.append(tuple(sorted(X)))
    return E,tuple(S)

def splice_step(F,L,G,R,i,k,A0,B0):
    """Lift one joined open path to either one or two constituent moves."""
    _,P=splice(F,L,G,R)
    assert k in P[i]
    x=k&15;y=k>>4
    if x:F,L=one_successor(F,L,i,(x<<1)|int(bool(y)),A0)
    if y:G,R=one_successor(G,R,i,(y<<1)|int(bool(x)),B0)
    return F,L,G,R

def split_minimal(F,L):
    """Inverse of splice iff cross-bank counts are the parity minimum.
    The two resulting route profiles still do not assert a physical separator.
    """
    B=columns(F,8);x=63
    for z in B[:4]:x^=z
    if x.bit_count()!=2:return None
    U=tuple(((m&15)<<1)|int(bool(x>>j&1)) for j,m in enumerate(F))
    V=tuple(((m>>4)<<1)|int(bool(x>>j&1)) for j,m in enumerate(F))
    S=[];T=[]
    for (a,b),P in zip(PAIRS,L):
        aa=[];bb=[];cross=0
        for k in P:
            r=k&15;s=k>>4
            if r and s:
                cross+=1;aa.append((r<<1)|1);bb.append((s<<1)|1)
            elif r:aa.append(r<<1)
            else:bb.append(s<<1)
        if cross!=int((x&((1<<a)|(1<<b))).bit_count()==1):return None
        S.append(tuple(sorted(aa)));T.append(tuple(sorted(bb)))
    return U,tuple(S),V,tuple(T)

def one_bridge_fibre(F):
    """Raw eight rows. Returns exact local two-hat closure/type information."""
    B=columns(F,8);x=63
    for k in B[:4]:x^=k
    if x.bit_count()!=2:return None,None,False
    U=(x,)+B[:4];V=(x,)+B[4:]
    a=R['rim'](U);b=R['rim'](V)
    return (A['captype'](U) if b is not None else None,
            A['captype'](V) if a is not None else None,
            a is not None and b is not None)

def bank_connection(E,U,V,avoid=()):
    """Actual maximum vertex-disjoint bank paths in a supplied exterior
    cubic multipole graph with distinct dummy leaves U and V.
    """
    drop=set(avoid)
    if drop&(set(U)|set(V)):raise ValueError('avoid real outside vertices, not dummy feet')
    assert not set(U)&set(V)
    E=tuple((a,b) for a,b in E if a not in drop and b not in drop)
    vertex=tuple(sorted(set(w for e in E for w in e)|set(U)|set(V)))
    I={v:i for i,v in enumerate(vertex)}
    n=len(vertex);s=2*n;t=s+1
    c=[{} for i in range(t+1)];real=set()
    def arc(a,b,k):
        c[a][b]=k;c[b].setdefault(a,0);real.add((a,b))
    for v in vertex:arc(2*I[v],2*I[v]+1,1)
    for a,b in E:
        arc(2*I[a]+1,2*I[b],1);arc(2*I[b]+1,2*I[a],1)
    for u in U:arc(s,2*I[u],1)
    for v in V:arc(2*I[v]+1,t,1)
    count=0
    while True:
        V0={s:s};W=[s]
        for a in W:
            for b in c[a]:
                if c[a][b] and b not in V0:V0[b]=a;W.append(b)
        if t not in V0:
            shore=tuple(v for v in vertex if 2*I[v] in V0)
            cut=tuple(v for v in vertex if 2*I[v] in V0 and 2*I[v]+1 not in V0)
            break
        count+=1;x=t
        while x!=s:
            y=V0[x];c[y][x]-=1;c[x][y]+=1;x=y
    # Unit flow paths; input and output arc pairs have no parallel arcs.
    paths=[]
    for i in range(count):
        W=[s];V0={s:s}
        for a in W:
            for b in c[a]:
                if (a,b) in real and not c[a][b] and b not in V0:V0[b]=a;W.append(b)
        assert t in V0
        x=t;F=[]
        while x!=s:
            y=V0[x];c[y][x]+=1
            if x<2*n and x%2==0:F.append(vertex[x//2])
            x=y
        paths.append(tuple(reversed(F)))
    return dict(number=count,paths=tuple(paths),residual_in_shore=shore,
                saturated_vertex_arcs=cut)

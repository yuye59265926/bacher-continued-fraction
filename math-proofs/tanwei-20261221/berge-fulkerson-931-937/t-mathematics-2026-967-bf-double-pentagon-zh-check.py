"""#967 author replay: independent geometry, cap masks, route pruning and 14-vertex lift."""
from collections import Counter,deque
from functools import lru_cache
from itertools import combinations,product
import sys
from pathlib import Path
from runpy import run_path
T=run_path(str(Path(__file__).with_name('t-tool-2026-bf-double-pentagon.py')))
A=T['A']

@lru_cache(None)
def independent_cap(B):
    E=((0,1),(1,2),(2,3),(3,4),(0,4));W=[0]*5
    for c in range(6):
        U={i for i in range(5) if not B[i]>>c&1}
        if not U:continue
        P=[L for L in combinations(range(5),len(U)//2)
           if len(U)%2==0 and {v for j in L for v in E[j]}==U]
        if len(P)!=1:return None
        for j in P[0]:W[j]|=1<<c
    if any(m.bit_count()!=2 for m in W):return None
    return tuple(W)

@lru_cache(None)
def independent_ext(U,d):
    return {(a,b):W for a,b in product(T['M'],repeat=2)
           if (W:=independent_cap(T['add_slots'](U,d,a,b))) is not None}

def matchings_on(E,D):
    @lru_cache(None)
    def go(V):
        if not V:return ((),)
        w=V&-V;R=[]
        for j,m in enumerate(D):
            if w&m and V&m==m:R.extend((j,)+H for H in go(V^m))
        return tuple(R)
    return go

def direct_seal(U,V,d,e):
    # 10-vertex internal collar, mask a colour's six external incidences.
    return any(x in independent_ext(U,d) for x in independent_ext(V,e))

def mate(L):
    if not L:return ((),)
    u,*Q=L
    return tuple(((u,v),)+R for v in Q for R in mate(tuple(x for x in Q if x!=v)))

@lru_cache(None)
def child_options(F):
    # Work with literal columns and bitwise exchange on two actual legs.
    P=A['columns'](F);Z=[]
    for a,b in combinations(range(6),2):
        m=(1<<a)|(1<<b)
        W=tuple(i for i,v in enumerate(P) if (v&m).bit_count()==1)
        if not W:continue
        S=[]
        for M in mate(W):
            V=set()
            for u,v in M:
                Q=list(P);Q[u]^=m;Q[v]^=m
                V.add(T['signature'](Q))
            S.append(frozenset(V))
        Z.append(tuple(S))
    return tuple(Z)

def audit_rank(d,e,book):
    D=tuple((A['columns'](F)[:3],A['columns'](F)[3:]) for F in book.Z.S)
    assert all(T['extensions'](U,d)==independent_ext(U,d) and
               T['extensions'](V,e)==independent_ext(V,e) for U,V in D)
    # Full patch independently solved through per-row internal matchings.
    H=tuple((i,(i+1)%5) for i in range(5));K=tuple((5+i,5+(i+1)%5) for i in range(5))
    E=H+K+((0,5),(d,5+e))
    mask=tuple((1<<a)|(1<<b) for a,b in E)
    g=matchings_on(E,mask)
    pos=tuple(i for i in range(5) if i not in (0,d))+tuple(5+i for i in range(5) if i not in (0,e))
    def full(F):
        Q=sorted((g(1023^sum(1<<pos[j] for j in range(6) if r>>j&1)) for r in F),key=len)
        W=[0]*len(E)
        def go(i):
            if i==6:return all(x==2 for x in W)
            for S in Q[i]:
                if any(W[j]==2 for j in S):continue
                for j in S:W[j]+=1
                if go(i+1):return True
                for j in S:W[j]-=1
            return False
        return go(0)
    V=set()
    for j,F in enumerate(book.Z.S):
        expect=full(F)
        assert bool(book.faces[j][2])==expect
        assert direct_seal(*D[j],d,e)==expect
        if not expect:V.add(F)
    size=[len(V)];rank={F:0 for F in book.Z.S if F not in V}
    while True:
        W={F for F in V if all(any(O<=V for O in P) for P in child_options(F))}
        if W==V:break
        for F in V-W:rank[F]=len(size)
        size.append(len(W));V=W
    assert tuple(size)==book.sizes and tuple(rank.get(x) for x in book.Z.S)==book.rank

def cyclic5(E):
    # Independent matching cuts suffice: move any vertex of shore-degree<=1
    # out of a minimum cyclic shore, preserving both cycles and reducing cut.
    N=[set() for _ in range(14)]
    for u,v in E:N[u].add(v);N[v].add(u)
    assert all(len(x)==3 for x in N)
    for v in range(14):
        assert all(w not in N[u] and N[u]&N[w]=={v} for u,w in combinations(N[v],2))
    for k in range(5):
        for F in combinations(E,k):
            if len(set(u for e in F for u in e))!=2*k:continue
            for a,b in F:N[a].remove(b);N[b].remove(a)
            Q=[0];seen={0}
            for i in Q:
                for j in N[i]-seen:seen.add(j);Q.append(j)
            assert len(seen)==14
            for a,b in F:N[a].add(b);N[b].add(a)

def example(D):
    H=tuple(range(5));K=tuple(range(5,10));P=(1,3,4,6,8,9);U=(10,11,13,12,10,13)
    e=T['edge']
    E=tuple(e(C[i],C[(i+1)%5]) for C in (H,K) for i in range(5))
    E+=((0,5),(2,7),(10,11),(11,12),(12,13))+tuple(e(a,b) for a,b in zip(P,U))
    cyclic5(E)
    B=T['collar_graph'](E,H,K);assert (B['d'],B['e'])==(2,2)
    Q=(48,48,12,48,12,48)
    V={e(a,b):m for a,b,m in zip(P,U,Q)}
    V.update({(10,11):3,(11,12):12,(12,13):3})
    # Actual six-row input on one hat complement, not just abstract ports.
    L,R,K0=T['region'](Q,2,2);assert not K0 and (L or R)
    cover,cap=(L,H) if L else (R,K)
    xy=min(cover);V.update(zip(B['link'],xy))
    V.update({e(cap[i],cap[(i+1)%5]):m for i,m in enumerate(cover[xy])})
    output=T['repair'](B,V,D)
    assert output['status']=='cap' and output['ranks']==(6,5,3,2,0)
    assert Counter(f for C in output['six'] for f in C)==dict.fromkeys(B['E'],2)
    assert all(len(C)==7 and len({v for e in C for v in e})==14 for C in output['six'])
    # Exact depth-two prefix with concrete path vertices, not abstract route alternatives.
    J=B['legs'];W={tuple(V[f] for f in B['L'])}
    def is_seal(F):return bool(T['region'](tuple(F[j] for j in J),2,2)[2])
    def after(V):
        for F in V:
            for p,_,E0 in T['real_moves'](B,F):
                M=list(F)
                for i in E0:M[i]^=p
                yield tuple(M)
    assert not any(map(is_seal,W));W=set(after(W));assert not any(map(is_seal,W))
    W=set(after(W));assert any(map(is_seal,W))

def main():
    U=A['Sieve']();S=[]
    for d,e,n,b,c in (
          (1,1,(517,399,176,67,35,34),4,184),
          (1,2,(481,338,188,99,72,55,39,34),7,220),
          (2,2,(465,313,153,89,71,49,35,34),6,236)):
        D=T['Ranks'](d,e,U);audit_rank(d,e,D)
        assert D.sizes==n and max(D.half_ranks)==b and D.half_ranks[0]==c
        print(d,e,D.sizes,b,c)
        S.append(D.fixed)
    assert S[0]==S[1]==S[2]
    example(D)
    print('PASS #967: three actual double-bridge patches, exact ranks 4/7/6 and cyclic-5 14-vertex actual cover.')

def single_attachment_diagnostic():
    """Different 8-port geometry; only bare no-seal, not named menus."""
    masks=tuple(i for i in range(256) if i.bit_count()%2==0)
    def rows():
        def go(F,a,b,k):
            if len(F)==5:
                m=255^b
                if a==255 and m.bit_count()%2==0 and m>=masks[k]:yield F+(m,)
                return
            for j in range(k,len(masks)):
                m=masks[j]
                if not m&b:yield from go(F+(m,),a|m,b|(a&m),j)
        return go((),0,0,0)
    maps=[]
    for x,y,z in product(range(2),repeat=3):
        p=tuple(range(4))[::1-2*x]+tuple(range(4,8))[::1-2*y]
        if z:p=p[4:]+p[:4]
        maps.append(tuple(sum(1<<p[i] for i in range(8) if m>>i&1) for m in range(256)))
    R=[];D={}
    for F in rows():
        if F in D:continue
        k=len(R);R.append(F)
        for p in maps:D[tuple(sorted(p[x] for x in F))]=k
    assert len(R)==15967 and len(D)==119610
    def can(F):
        V=tuple(sum(1<<c for c,m in enumerate(F) if m>>j&1) for j in range(8))
        a=63^V[0]^V[1]^V[2]^V[3]
        if a.bit_count()!=2:return False,False
        return bool(T['rim']((a,)+V[:4])),bool(T['rim']((a,)+V[4:]))
    E=tuple(map(can,R))
    W={i for i,(a,b) in enumerate(E) if not (a and b)}
    assert len(W)==15377 and sum(any(E[i]) for i in W)==2696
    @lru_cache(None)
    def bits(m):
        return tuple(tuple((1<<a)|(1<<b) for a,b in L)
                     for L in mate(tuple(i for i in range(8) if m>>i&1)))
    @lru_cache(None)
    def subsets(V):
        W=(0,)
        for a in V:W=W+tuple(b^a for b in W)
        return W
    palettes=tuple(combinations(range(6),2));partitions=mate(tuple(range(6)))
    def good(F):
        O={}
        for a,b in palettes:
            V=set()
            for M in bits(F[a]^F[b]):
                S=subsets(M)
                for m in S:
                    G=list(F);G[a]^=m;G[b]^=m
                    if D[tuple(sorted(G))] not in W:break
                else:V.add(S)
            if not V:return False
            O[a,b]=tuple(V)
        for P in partitions:
            if sum(F[a]!=F[b] for a,b in P)<2:continue
            for Q in product(*(O[a,b] for a,b in P)):
                for V in product(*Q):
                    if sum(bool(m) for m in V)<2:continue
                    G=list(F)
                    for (a,b),m in zip(P,V):G[a]^=m;G[b]^=m
                    if D[tuple(sorted(G))] not in W:break
                else:break
            else:return False
        return True
    assert all(good(R[i]) for i in W)
    print('Boundary-only one-link diagnostic: 15377 classes unchanged, 2696 with a one-side completion.')

if __name__=='__main__':
    main()
    if '--single' in sys.argv:single_attachment_diagnostic()

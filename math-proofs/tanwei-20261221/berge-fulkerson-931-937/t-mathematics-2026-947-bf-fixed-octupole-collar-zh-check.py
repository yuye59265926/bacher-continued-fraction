
"""#947 author replay: stdlib + A470 and pre-existing A457 for cyclic cut enumeration."""
from runpy import run_path
from pathlib import Path
from itertools import combinations,permutations,product
from collections import Counter

def local(p):return run_path(str(Path(__file__).with_name(p)))
A=local('t-tool-2026-bf-fixed-octupole-collar.py')
C=local('t-tool-2026-cubic-small-cycle-cuts.py')
D0=(
    (4,12,3),(5,17,3),(6,34,12),(7,42,12),(8,14,48),(9,22,48),(10,13,48),
    (11,41,48),(15,29,12),(16,38,48),(17,27,12),(17,40,48),(18,19,5),(18,33,40),
    (18,42,18),(19,27,18),(19,32,40),(20,21,36),(20,24,17),(20,31,10),(21,33,17),
    (21,40,10),(22,33,6),(22,36,9),(23,24,6),(23,34,48),(23,38,9),(24,25,40),
    (25,32,17),(25,39,6),(26,29,18),(26,30,33),(26,43,12),(27,29,33),(28,31,33),
    (28,35,12),(28,43,18),(30,36,20),(30,41,10),(31,37,20),(32,38,6),(34,35,3),
    (35,39,48),(36,37,34),(37,39,9),(40,41,5),(42,43,33),
)

D1=(
    (4,12,3),(5,38,3),(6,22,12),(7,18,12),(8,26,48),(9,42,48),(10,13,48),
    (11,17,48),(14,34,48),(15,39,12),(16,30,48),(17,39,3),(17,41,12),(18,23,3),
    (18,29,48),(19,22,48),(19,34,3),(19,43,12),(20,24,12),(20,29,3),(20,32,48),
    (21,25,3),(21,31,48),(21,35,12),(22,28,3),(23,32,12),(23,37,48),(24,41,3),
    (24,43,48),(25,36,48),(25,37,12),(26,35,3),(26,38,12),(27,32,3),(27,33,12),
    (27,38,48),(28,36,12),(28,41,48),(29,42,12),(30,31,12),(30,42,3),(31,43,3),
    (33,35,48),(33,37,3),(34,40,12),(36,40,3),(39,40,48),
)

D2=(
    (4,12,3),(5,27,3),(6,29,12),(7,21,12),(8,36,48),(9,33,48),(10,13,48),
    (11,40,48),(14,20,48),(15,33,12),(16,25,48),(17,25,12),(17,29,48),(17,38,3),
    (18,24,48),(18,35,12),(18,42,3),(19,35,48),(19,40,12),(19,43,3),(20,28,3),
    (20,37,12),(21,24,3),(21,30,48),(22,27,12),(22,28,48),(22,34,3),(23,26,48),
    (23,30,3),(23,31,12),(24,32,12),(25,37,3),(26,32,3),(26,38,12),(27,42,48),
    (28,41,12),(29,35,3),(30,34,12),(31,33,3),(31,43,48),(32,39,48),(34,37,48),
    (36,40,3),(36,42,12),(38,41,48),(39,41,3),(39,43,12),
)

def body():
    W=A['W'];P=A['P'];Z=A['B'];GB=A['GB'];T=A['T'];M=tuple(A['phase']())
    # Independent perfect-matching recursion on internal W with prescribed stubs.
    def pm(U):
        if not U:yield ();return
        u=min(U)
        for e in W:
            if u not in e:continue
            v=sum(e)-u
            if v in U:
                for F in pm(U-{u,v}):yield tuple(sorted((e,)+F))
    for k in range(3):
        S={P[i] for i,t in enumerate(T) if t==k}
        rows=tuple(pm(set(range(12))-S))
        assert len(rows)==2 and set(rows[0]).isdisjoint(rows[1])
        assert all(tuple(sorted(e for e in W if X[e]>>c&1)) in rows for X in M for c in (2*k,2*k+1))
    assert len({tuple(sorted(q.items())) for q in M})==8
    for X in M:
        for u in range(12):
            Q=[z for e,z in X.items() if u in e]+[GB[T[P.index(u)]]] if u in P else [z for e,z in X.items() if u in e]
            assert len(Q)==3 and sum(Q)==63 and all(not z&y for z,y in combinations(Q,2))
    W0=A['matrices']()
    assert W0[0,1]==(((0,2),(1,3)),((0,3),(1,2)))
    for k,(u,v) in enumerate(((0,1),(2,3))):
        assert set(W0[k,2])=={tuple(sorted(Q)) for Q in (
            ((u,4),(v,5),(6,7)),((u,5),(v,4),(6,7)),((u,4),(v,7),(5,6)),((u,7),(v,4),(5,6)))}
    X=(0,0,1,1,2,2,2,2)
    for q,J in W0.items():
        assert {tuple(sorted((u,v))) for I in J for u,v in I if X[u]!=X[v]}=={
            (u,v) for u,v in combinations(range(8),2) if {X[u],X[v]}==set(q) and 6 not in (u,v)}
        E=tuple(i for i in range(8) if X[i] in q)+tuple(range(8,12))
        assert sum(all((8,9) not in A['paste'](I,O) for I in J) for O in A['matchings'](E))==(
            62 if q==(0,1) else 478)
    for k,(u,v) in enumerate(((0,1),(2,3))):
        for short,long in ((u,v),(v,u)):
            for p,q in ((8,9),(9,8)):
                for O in A['matchings']((long,4,5,7,10,11)):
                    R=A['paste'];J=W0[k,2]
                    blocked=all((8,9) not in R(I,O+((short,p),(6,q))) for I in J)
                    assert blocked==all(any(vv in e and sum(e)-vv in (4,5,7) for e in O) for vv in (10,11))

def thirds():
    T=A['T'];GB=A['GB'];Mask=[tuple(i for i in range(6) if gp>>i&1) for gp in GB]
    P=A['P'];N={12+i:i for i in range(8)}
    W={}
    for a,b in combinations(range(6),2):
     if a//2==b//2:continue
     Q=[]
     for J in A['phase']():
      J.update({(v,12+i):GB[T[i]] for i,v in enumerate(P)})
      Q.append(A['real_pairs'](A['pairwalk'](J,a,b),N))
     W[a,b]=W[b,a]=Q
    safe=[];unknown=[]
    for S,L in permutations(range(3),2):
     P0=tuple(i for i,t in enumerate(T) if t==S);P1=tuple(i for i,t in enumerate(T) if t==L)
     for a,(b,d) in product(P0,permutations(P1,2)):
      fixed=((a,8),(b,9),(d,10))
      free=tuple(sorted((set(P0)|set(P1)|{8,9,10,12})-{a,b,d,8,9,10}))
      possible=tuple(k+fixed for k in A['matchings'](free));v=[]
      for aa,bb in product(Mask[S],Mask[L]):
       v.append(tuple(sum(1<<j for j,I in enumerate(W[aa,bb]) if (8,9) not in A['paste'](I,O)) for O in possible))
      flags=tuple(sum(not(p&q) for p,q in product(v[i],v[j])) for i,j in ((0,3),(1,2)))
      P2=tuple(tuple(x.bit_count() for x in row) for row in v)
      rec=(a,b,d,flags,P2[0])
      if not all(flags):safe.append(rec)
      else:unknown.append(rec)
    assert len(safe)==36 and len(unknown)==36
    S={(a,b,d) for a,b,d,_,_ in safe}
    assert S=={(a,b,d) for a,b,d in permutations(range(8),3) if T[a]!=T[b]==T[d] and
              ((a<4 and b<4) or (a<4 and (b,d) in {(5,4),(6,4),(6,5),(6,7),(7,4)})
               or (a in (4,6) and b<4))}

def connected(n,E):
    Q=[0];V={0}
    for a in Q:
        for e in E:
            if a in e:
                b=sum(e)-a
                if b not in V:V.add(b);Q.append(b)
    return len(V)==n

def replay(j,data):
    cap=A['HAT'];hat=tuple(tuple(sorted((cap[i],cap[(i+1)%5]))) for i in range(5))
    E={**dict(zip(A['W'],A['B'])),**{(u,v):y for u,v,y in data}}
    G=set(E)|set(hat)
    assert len(G)==66 and Counter(u for e in G for u in e)==dict.fromkeys(range(44),3)
    assert connected(44,G) and all(connected(44,G-{e}) for e in G)
    assert all(not (set(u for u in range(44) if tuple(sorted((a,u))) in G) &
                    set(u for u in range(44) if tuple(sorted((b,u))) in G))
               for a,b in G)
    adj=[{sum(e)-u for e in G if u in e} for u in range(44)]
    assert all(len(adj[u]&adj[v])<2 for u,v in combinations(range(44),2))
    Q=tuple(C['cyclic_cubic_cuts'](44,tuple(sorted(G)),lo=1,hi=5))
    assert any(set(S)==set(cap) or set(range(44))-set(S)==set(cap) for e,S in Q)
    assert all(len(e)==5 and min(len(S),44-len(S))==5 for e,S in Q)
    Y=A['collar'](44,E)
    assert Y['direct']==(((1,0),(2,6),(3,4)) if j==0 else ((1,0),(2,6)))
    assert sum(any((8,9) in r for r in R) for _,R in Y['restrictions'].values())==(0,0,4)[j]
    assert Y['admits_12']==(j==2)
    d=Y['double']
    assert bool(d)==(j<2)
    if d:
        assert d['targets']==((3,3) if j==0 else (3,5)),(j,d)
        BF=d['capped']
        assert set(BF)==G
        for v in range(44):
            U=[z for e,z in BF.items() if v in e]
            assert len(U)==3 and sum(U)==63 and all(z.bit_count()==2 for z in U) and all(not a&b for a,b in combinations(U,2))
    else:
        assert {R for _,R in Y['restrictions'].values()}=={(((8,9),(10,12)),)}
        # A different singleton group opens two physical paths; the control is not case XI.
        F=dict(E)
        for a,b,x,y in ((2,5,13,14),(3,4,13,15)):
            end,L=A['pairwalk'](F,a,b)[x];assert end==y
            for e in L:F[e]^=(1<<a)|(1<<b)
        assert A['title'](A['cover'](44,F,cap))==((1,2),(1,5))
        BF=A['cap_fill'](44,F,cap);assert set(BF)==G
        assert tuple(BF[e] for e in sorted(hat))==(48,12,3,40,3)
        for v in range(44):
            U=[z for e,z in BF.items() if v in e]
            assert len(U)==3 and sum(U)==63 and all(z.bit_count()==2 for z in U) and all(not a&b for a,b in combinations(U,2))
    return E

def main():
    body();thirds()
    graphs=[replay(i,D) for i,D in enumerate((D0,D1,D2))]
    print('PASS #947: 8 phases, 36/72 triple incidence exclusions, actual same/different-target doubles, and real frozen-collar countercontrol')
    return graphs
if __name__=='__main__':main()

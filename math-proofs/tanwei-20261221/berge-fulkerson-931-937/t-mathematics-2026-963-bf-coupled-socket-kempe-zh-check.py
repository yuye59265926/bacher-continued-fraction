"""#963 cold replay (standard library, A486 -> A485 -> A480).
The two named physical covers are data, not an ongoing graph search.
"""
from itertools import combinations,product
from collections import Counter
from pathlib import Path
from runpy import run_path
from random import Random
T=run_path(str(Path(__file__).with_name('t-tool-2026-bf-socket-kempe.py')))
A=T['A'];P=T['P']
H36=[[[0,1],[0,4],[0,25],[1,2],[1,8],[2,3],[2,18],[3,4],[3,5],[4,33],[5,20],[5,26],[6,13],[6,14],[6,15],[7,28],[7,33],[7,35],[8,11],[8,27],[9,19],[9,23],[9,30],[10,17],[10,23],[10,25],[11,16],[11,19],[12,13],[12,14],[12,29],[13,30],[14,26],[15,31],[15,34],[16,21],[16,35],[17,20],[17,27],[18,22],[18,26],[19,22],[20,29],[21,23],[21,27],[22,34],[24,28],[24,30],[24,32],[25,29],[28,31],[31,34],[32,33],[32,35]],[12,3,48,3,3,12,48,18,40,5,3,36,24,48,12,10,20,33,12,34,17,10,5,33,18,12,12,5,10,48,20,33,34,17,5,10,48,17,9,34,10,12,18,33,34,48,5,24,6]]
H44=[[[0,1],[0,4],[0,30],[1,2],[1,41],[2,3],[2,11],[3,4],[3,14],[4,25],[5,20],[5,25],[5,32],[6,8],[6,30],[6,31],[7,12],[7,13],[7,20],[8,15],[8,25],[9,10],[9,31],[9,35],[10,12],[10,21],[11,16],[11,28],[12,24],[13,23],[13,39],[14,27],[14,40],[15,41],[15,43],[16,17],[16,30],[17,34],[17,43],[18,23],[18,26],[18,32],[19,21],[19,24],[19,39],[20,38],[21,32],[22,28],[22,29],[22,35],[23,43],[24,42],[26,34],[26,36],[27,29],[27,36],[28,42],[29,33],[31,37],[33,38],[33,40],[34,35],[36,41],[37,38],[37,42],[39,40]],[12,3,48,3,3,33,12,18,5,34,24,34,9,20,10,48,18,33,12,5,40,6,9,24,6,48,12,48,48,5,40,17,5,18,17,6,40,18,36,9,10,5,18,12,33,40,3,40,17,17,34,36,34,6,20,9,18,12,33,24,6]]

def pole(data):
    E,Z=data
    B=A['geometry'](tuple(map(tuple,E)),range(5))
    A['check'](B,Z)
    assert tuple(Z[i] for i in B['P'])==P['AB']
    return B,Z

def actual_six(B,R):
    E=B['E'];S=R['six'];n=len({u for e in E for u in e})
    assert len(S)==6 and Counter(e for U in S for e in U)==dict.fromkeys(E,2)
    assert all(len(U)==n//2 and len({u for e in U for u in e})==n for U in S)
    assert tuple(R['boundary']) and A['cap'](R['boundary']) is not None

def base(B,Z):
    r=lambda p,j:P['paths'](B,Z,p)[j][0]
    assert r(33,2)==1 and r(34,2)==3 and r(18,2)==3
    assert r(6,0)==r(10,0)==4 and r(5,0) in (1,3) and r(9,0) in (1,3)
    # Verify all *initial* boundary possibilities from disjoint hue pairs,
    # including the XZ single-route switch, not just the final query pair.
    K=tuple((1<<a)|(1<<b) for a,b in combinations(range(6),2))
    choices={p:((),)+tuple(dict.fromkeys(U for _,U in P['paths'](B,Z,p).values())) for p in K}
    Q=set()
    for k in range(4):
        for U in combinations(K,k):
            if (sum(U)).bit_count()!=2*k:continue
            for F in product(*(choices[p] for p in U)):
                Y=P['changed'](B,Z,tuple(zip(U,F)))
                bd=tuple(Y[i] for i in B['P'])
                if bd in Q:continue
                Q.add(bd)
                v=A['type5'](bd)
                assert A['cap'](bd) is None and v!=('star',)
                assert (len(v)==2 and ((v[0]!=v[1] and any(e in ((1,3),(1,4),(2,4),(2,5),(3,5)) for e in v))
                        or v[0]==v[1] and v[0] in ((1,3),(1,4),(2,4),(2,5))))
    return len(Q)

def cyclic5(E):
    # A minimum cyclic cut in a cubic graph has no incident cut edges:
    # move a vertex of internal degree <=1 to the other shore.
    # Conversely removal of independent edges keeps min degree >=2.
    n=len({u for e in E for u in e});adj=[0]*n
    for u,v in E:adj[u]|=1<<v;adj[v]|=1<<u
    assert all(m.bit_count()==3 for m in adj)
    for v in range(n):
        N=[u for u in range(n) if adj[v]>>u&1]
        assert all(not (adj[x]>>y&1) and (adj[x]&adj[y])==1<<v for x,y in combinations(N,2))
    I=tuple((1<<u)|(1<<v) for u,v in E)
    count=[0]*5
    def flow():
        seen=frontier=1
        while frontier:
            t=frontier&-frontier;frontier^=t
            r=adj[t.bit_length()-1]&~seen
            frontier|=r;seen|=r
        return seen.bit_count()
    def rec(j,used,k,L):
        if not k:
            count[L]+=1
            assert flow()==n
            return
        for i in range(j,len(E)):
            if I[i]&used:continue
            u,v=E[i]
            adj[u]^=1<<v;adj[v]^=1<<u
            rec(i+1,used|I[i],k-1,L)
            adj[u]^=1<<v;adj[v]^=1<<u
    for l in range(5):rec(0,0,l,l)
    return tuple(count)

def ring_sync():
    E=tuple((i,(i+1)%10) for i in range(10))+((0,5),(4,6),(2,8),(1,10),(3,11),(7,12),(9,13))
    G=dict(E=E,c=(1,2)*5+(4,)*7,ports=(10,11,12,13))
    W,Q,V,U=T['projected_model'](G,4,1,2)
    assert tuple(map(len,U.values()))==(10,)
    x=tuple(Q);assert len(x)==1
    op=T['endpoint_pair']
    assert op(W,Q,V)==op(W,Q,V,x)==((10,12),(11,13))
    w,q=T['reduce_ports'](W,Q)
    assert not q and op(w,q,V)==((10,12),(11,13))
    bad=T['involution']([(a,b) for a,b in T['pairs'](W) if (a,b)!=(0,5)])
    M={0:(((1,4),(2,3)),((1,2),(3,4))),1:(((6,7),(8,9)),((6,9),(7,8)))}
    # Splitting one actual phase into two fabricated independent phases lies.
    assert op(bad,M,V,(0,))==((10,13),(11,12))
    w=T['involution']((i,10+i) for i in range(4));v=(10,11,12,13)
    m={7:(((0,1),(2,3)),((0,3),(1,2)))}
    a=op(w,m,v);b=op(w,m,v,(7,))
    assert T['coupled_router'](((w,m,v,a),(w,m,v,b)))['status']=='rigid'

def generated():
    r=Random(198963)
    def panel():
        K=r.randint(0,4);W={};M={}
        m=0
        for j in range(K):
            n=2*r.randint(2,5)
            U=list(range(m,m+n));m+=n
            M[j]=(tuple(zip(U[::2],U[1::2])),
                  tuple(sorted(tuple(sorted((U[i],U[(i+1)%n]))) for i in range(1,n,2))))
        V=tuple(range(m,m+4));R=list(range(m+4));r.shuffle(R)
        return T['involution'](zip(R[::2],R[1::2])),M,V
    classes=(((0,1),(2,3)),((0,2),(1,3)),((0,3),(1,2)))
    def exact(S):
        W,Q,V=S
        k=tuple(sorted(Q));w,q=T['reduce_ports'](W,Q)
        result={}
        for b in product((0,1),repeat=len(k)):
            E=tuple(j for j,t in zip(k,b) if t)
            e=T['endpoint_pair'](W,Q,V,E);assert e==T['endpoint_pair'](w,q,V,E)
            result[E]=e
        a=T['phase_router'](W,Q,V)
        assert (a['status']=='changed')==(len(set(result.values()))>1)
        c=r.choice(classes);bad=tuple(tuple(V[i] for i in L) for L in c)
        return W,Q,V,bad
    for _ in range(180):
        X=tuple(exact(panel()) for j in range(2))
        K=sorted(set(X[0][1])|set(X[1][1]))
        w=False
        for b in product((0,1),repeat=len(K)):
            S=tuple(j for j,t in zip(K,b) if t)
            if all(T['endpoint_pair'](*U[:3],S)!=U[3] for U in X):w=True
        assert (T['coupled_router'](X)['status']=='changed')==w

def main():
    B,Z=pole(H36)
    n0=base(B,Z)
    R=T['clamped'](B,Z,budget=0);actual_six(B,R)
    assert R['boundary']==(10,36,17,3,3)
    U=R['domains'][0]
    assert U['answer']['reduced']==((8,4),) and U['answer']['hard_branches']==0
    G=P['projection'](B,Z,7)
    assert len(T['projected_model'](G,4,2,1)[3][8])==8
    B,Z=pole(H44)
    n1=base(B,Z)
    assert n0==n1
    count=cyclic5(B['E'])
    assert all(T['clamped'](B,Z,t=t)['status']=='clamp_rigid' for t in (4,8))
    R=T['coupled'](B,Z);actual_six(B,R)
    assert R['phases']==(5,) and len(R['operations'][0][1])==22
    assert R['boundary']==(10,3,17,5,34) and R['shared_branches']==1
    assert R['reduced']==(((5,4),(8,6)),((5,6),(8,4)))
    old=P['paths'](B,Z,33);S=set(U for _,U in old.values())
    F=P['changed'](B,Z,R['operations'][:1]);new=P['paths'](B,F,33)
    assert new[2][0]==4 and S.isdisjoint(U for _,U in new.values())
    ring_sync()
    generated()
    print('PASS #963: physical 8->4, cyclic-5 coupled cap beyond clamping,'
          ' synchronized 10-ring, 360 wired panels / 180 coupled checks;',
          n0,n1,count)
if __name__=='__main__':main()

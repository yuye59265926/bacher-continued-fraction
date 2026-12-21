
"""#948: 3-contact classification and genuine 44-vertex optimal/control replays.
Local dependencies A471, A470, prior #947 check (for one graph), and its shared A457.
No old main is rerun. The mathematical audit checks all actual certificate leaves.
"""
from pathlib import Path
from runpy import run_path
from collections import Counter
from itertools import combinations,permutations,product
def local(f):return run_path(str(Path(__file__).with_name(f)))
A=local('t-tool-2026-bf-multipole-gluing-strategy.py')
M=local('t-tool-2026-bf-fixed-octupole-collar.py')
X=local('t-mathematics-2026-947-bf-fixed-octupole-collar-zh-check.py')
C=X['C']
def compose(pins,chi):
    # pins tuples (cap 0..4, W 0..7), chi=(W group per cap role singleton x,major,singleton4)
    cap=M['HAT'];P=M['P'];T=M['T'];W=M['W']
    C5=tuple(tuple(sorted((cap[i],cap[(i+1)%5]))) for i in range(5))
    G=W+C5+tuple((P[w],12+i) for i,w in pins)
    pp={w for i,w in pins};ii={i for i,w in pins}
    sites=tuple(P[w] for w in range(8) if w not in pp)+tuple(v for i,v in enumerate(cap) if i not in ii)
    tg=(chi[0],chi[1],chi[1],chi[2],chi[1])
    tags=tuple(T[w] for w in range(8) if w not in pp)+tuple(k for j,k in enumerate(tg) if j not in ii)
    profile=tuple(sorted(sum(1<<j for j,x in enumerate(tags) if x==t) for t in range(3) for _ in range(2)))
    return G+tuple((v,17+j) for j,v in enumerate(sites)),profile

def geometries():
    n=17;A=[0]*n;cap=M['HAT'];W=M['W']
    C5=tuple(tuple(sorted((cap[i],cap[(i+1)%5]))) for i in range(5))
    for u,v in W+C5:A[u]|=1<<v;A[v]|=1<<u
    F=[0]*(1<<n);L=[]
    for s in range(1,1<<n):
        b=s&-s;i=b.bit_length()-1
        F[s]=F[s-b]+(s&A[i]).bit_count()
        l=s.bit_count()
        if l in (3,4) and F[s]+3>=l or l>=6 and 3*l-2*(F[s]+3)<=5:
            L.append((s,l,F[s]))
    return tuple(L)
def invalid(L,pins):
    E=tuple((1<<(4+w))|(1<<(12+i)) for i,w in pins)
    for s,l,b in L:
        b+=sum(s&e==e for e in E)
        if l in (3,4) and b>=l or l>=6 and 3*l-2*b<=5:return s

def geometrical_cases(n=3):
    T=M['T'];G=geometries()
    for I in combinations(range(5),n):
        for chi in permutations(range(3)):
            tg=(chi[0],chi[1],chi[1],chi[2],chi[1])
            for w in product(*(tuple(i for i,t in enumerate(T) if t==tg[j]) for j in I)):
                if len(set(w))!=n:continue
                pins=tuple(zip(I,w))
                yield pins,chi,invalid(G,pins)


EXPECT={
(1,2,3):(16,48,8),(1,2,4):(36,44,16),(1,2,5):(16,48,8),(1,3,4):(36,44,16),
(1,3,5):(16,52,4),(1,4,5):(36,52,8),(2,3,4):(16,48,8),(2,3,5):(36,0,12),
(2,4,5):(16,52,4),(3,4,5):(16,48,8)}
def census():
    N=Counter()
    for pins,chi,bad in geometrical_cases():
        where=tuple(i+1 for i,w in pins)
        E,P=compose(pins,chi)
        if bad:
            k=bad.bit_count()
            s=sum(1 for u,v in E if v<17 and bad>>u&1 and bad>>v&1)
            assert (k in (3,4) and s>=k) or (k>=6 and 3*k-2*s<=5)
            N[where,'geometry']+=1
            continue
        Q=A['fixed'](17,E,7)
        d=next((d for d in range(3) if (t:=A['plan'](P,Q,7,d)) is not None),None)
        assert d is not None and A['audit'](t,17,E,7,P,d)
        N[where,d]+=1
    assert N==Counter({(where,j):v for where,S in EXPECT.items()
                      for j,v in zip(('geometry',0,2),S) if v})
    assert tuple(sum(N[w,k] for w in EXPECT) for k in ('geometry',0,2))==(240,436,92)

SHARP=(
    (4,12,3),(5,35,3),(6,31,12),(7,30,12),(8,13,48),(9,18,48),(10,14,48),
    (11,28,48),(15,41,12),(16,19,48),(17,21,12),(17,29,48),(17,34,3),(18,33,9),
    (18,39,6),(19,32,9),(19,37,6),(20,25,34),(20,42,17),(20,43,12),(21,40,17),
    (21,42,34),(22,23,3),(22,35,36),(22,38,24),(23,25,24),(23,34,36),(24,25,5),
    (24,35,24),(24,41,34),(26,29,12),(26,30,18),(26,31,33),(27,32,18),(27,39,33),
    (27,40,12),(28,29,3),(28,42,12),(30,38,33),(31,33,18),(32,33,36),(34,39,24),
    (36,37,40),(36,38,6),(36,43,17),(37,41,17),(40,43,34),
)

def control(E,pins,chi,minimum):
    G,P=compose(pins,chi)
    ECap={e for e in G if 12<=e[0]<e[1]<17}
    n=44
    H=set(E)|ECap
    assert len(H)==66 and Counter(v for e in H for v in e)==dict.fromkeys(range(n),3)
    assert X['connected'](n,H) and all(X['connected'](n,H-{e}) for e in H)
    cuts=tuple(C['cyclic_cubic_cuts'](n,tuple(sorted(H)),lo=1,hi=5))
    assert all(len(J)==5 and min(len(S),n-len(S))==5 for J,S in cuts)
    assert any(set(S)==set(M['HAT']) or set(range(n))-set(S)==set(M['HAT']) for J,S in cuts)
    assert M['title'](M['cover'](n,E,M['HAT']))==((1,4),(1,4))
    assert tuple(E[e] for e in M['W'])==M['B']
    assert tuple(sorted((v-12,u-4) for u,v in E if u<12<=v<17))==pins
    U=tuple(u for u,v in G if v>=17)
    leaves=tuple(range(n,n+len(U)));Q=dict(zip(U,leaves))
    R={tuple(sorted((Q.get(u,u),v))):z for (u,v),z in E.items() if v>=17}
    tips=tuple(next(e for e in R if v in e) for v in leaves)
    P1,_=A['ordered'](R,tips);assert P1==P
    query=A['fixed'](17,G,len(U))
    inverse=dict(zip(leaves,U))
    def check(z,J):
        F={tuple(sorted((inverse.get(u,u),inverse.get(v,v)))):z[e] for e in z for u,v in (e,)}
        F.update({e:w for e,w in zip(G,J) if e[1]<17})
        assert F.keys()==H
        assert all(F[tuple(sorted((u,v))) ]==J[i] for i,(u,x) in enumerate(G) if x>=17 for v in (
            next(w for w in tips[x-17] if w!=leaves[x-17]),))
        for v in range(n):
            T=tuple(w for e,w in F.items() if v in e)
            assert len(T)==3 and sum(T)==63 and all(w.bit_count()==2 for w in T) and all(not a&b for a,b in combinations(T,2))
    if minimum==2:
        t=A['plan'](P,query,len(U),2)
        assert A['audit'](t,17,G,len(U),P,2)
        z,J,L=A['execute'](t,R,tips,leaves,M['pairwalk'],len(G))
        assert len(L)==2;check(z,J)

    # Independent physical reachability search. Only switches on exterior open paths.
    Q0=[(R,())];order=tuple(sorted(R));seen={tuple(R[e] for e in order)}
    qresult=None
    for state,old in Q0:
        boundary,o=A['ordered'](state,tips)
        w=query(boundary)
        if w is not None:
            qresult=old
            check(state,A['mask_cover'](w,o,len(G)))
            break
        if len(old)>=minimum:continue
        for a,b in combinations(range(6),2):
            for u,(v,L) in M['pairwalk'](state,a,b).items():
                if not n<=u<v:continue
                F={**state,**{e:state[e]^((1<<a)|(1<<b)) for e in L}}
                h=tuple(F[e] for e in order)
                if h not in seen:seen.add(h);Q0.append((F,old+((a,b,u-n,v-n),)))
    assert qresult is not None and len(qresult)==minimum
    return qresult

def main():
    census()
    for D,P,d in ((SHARP,((0,0),(1,4),(2,6)),2),(X['D2'],((0,0),(1,6)),3)):
        E={**dict(zip(M['W'],M['B'])),**{(a,b):v for a,b,v in D}}
        q=control(E,P,(0,2,1),d)
        print('literal optimal exterior open switch length',d,q)
    print('PASS #948: 768 roles; 240 geometry, 436 literal refill, 92 two-open-switch strategies.')
if __name__=='__main__':main()

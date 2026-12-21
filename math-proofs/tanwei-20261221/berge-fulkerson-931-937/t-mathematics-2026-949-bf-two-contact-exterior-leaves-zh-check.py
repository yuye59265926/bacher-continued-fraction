
"""#949 author proof replay: two direct edges, outside 3-foot vertex vs up to three leaves.
No old main is run. Physical graph controls have pre-frozen edge dictionaries.
"""
from pathlib import Path
from runpy import run_path
from collections import Counter
from itertools import combinations

def local(p):return run_path(str(Path(__file__).with_name(p)))
X=local('t-mathematics-2026-948-bf-three-contact-sevenpole-zh-check.py')
M=X['M'];A=X['A'];C=X['C'];R=X['X']
B=local('t-tool-2026-bf-pure-collar-buds.py')
D0=(
    (4,12,3),(5,17,3),(6,35,12),(7,39,12),(8,13,48),(9,17,48),(10,31,48),
    (11,30,48),(14,25,48),(15,17,12),(16,24,48),(18,19,20),(18,21,40),(18,23,3),
    (19,20,40),(19,24,3),(20,26,6),(20,43,17),(21,27,6),(21,39,17),(22,23,24),
    (22,25,3),(22,42,36),(23,43,36),(24,38,12),(25,40,12),(26,34,33),(26,37,24),
    (27,33,24),(27,35,33),(28,32,24),(28,33,5),(28,41,34),(29,32,5),(29,36,24),
    (29,39,34),(30,36,5),(30,42,10),(31,37,5),(31,43,10),(32,38,34),(33,37,34),
    (34,35,18),(34,41,12),(36,40,34),(38,42,17),(40,41,17),
)

D1=(
    (4,12,3),(5,17,3),(6,18,12),(7,19,12),(8,23,48),(9,18,48),(10,13,48),
    (11,19,48),(14,22,48),(15,17,12),(16,40,48),(17,41,48),(18,34,3),(19,30,3),
    (20,21,20),(20,27,10),(20,42,33),(21,23,10),(21,43,33),(22,23,5),(22,26,10),
    (24,25,9),(24,26,36),(24,38,18),(25,30,36),(25,43,18),(26,32,17),(27,31,36),
    (27,33,17),(28,29,3),(28,32,40),(28,35,20),(29,34,20),(29,39,40),(30,31,24),
    (31,41,3),(32,33,6),(33,37,40),(34,38,40),(35,36,40),(35,40,3),(36,37,18),
    (36,38,5),(37,39,5),(39,42,18),(40,42,12),(41,43,12),
)

def base(pins,chi):
    E,P=X['compose'](pins,chi)
    tags=tuple((chi[0],chi[1],chi[1],chi[2],chi[1])[i] for i in range(5) if i not in dict(pins))
    gone={w for i,w in pins}
    tags=tuple(M['T'][i] for i in range(8) if i not in gone)+tags
    return E[:-9],{v:g for (v,e),g in zip(E[-9:],tags)}

def case(E,m,N,L):
    n,H,P=B['absorb'](17,E,m,L)
    r=len(H)-sum(v<n for u,v in H)
    fail=B['local_geometry'](L,*N)
    if fail:
        a,s=fail
        V={x for e in H if e[1]<n for x in e}
        if a=='cycle':
            assert len(set(s)) in (3,4) and all(tuple(sorted((u,v))) in H for u,v in zip(s,s[1:]+s[:1]))
        else:
            F={u for u in range(17) if s>>u&1}|set(range(17,n))
            d=sum((u in F)!=(v in F) for u,v in H)
            assert len(F)>5 and d<=5 and F<=V
        return a
    Q=A['fixed'](n,H,r)
    for d in range(3):
        w=A['plan'](P,Q,r,d)
        if w is not None:
            assert A['audit'](w,n,H,r,P,d)
            return d

def census():
    roots=Counter();diag={};tri=Counter();S=Counter();U=Counter();V=Counter()
    for pins,chi,bad in X['geometrical_cases'](2):
        roots[bool(bad)]+=1
        if bad:continue
        E,m=base(pins,chi)
        if pins not in diag:diag[pins]=B['geometry_base'](17,E)
        N=diag[pins]
        for p in combinations(m,3):
            if len({m[v] for v in p})==3:tri[case(E,m,N,(p,))]+=1
        need=[]
        for p in combinations(m,2):
            if m[p[0]]==m[p[1]]:continue
            k=case(E,m,N,(p,));S[k]+=1
            if k is None:need.append(p)
        pairs=set()
        for L in combinations(need,2):
            if len(set(sum(L,())))!=4:continue
            k=case(E,m,N,L);U[k]+=1
            if k is None:pairs.add(L)
        for L in combinations(need,3):
            if not all(G in pairs for G in combinations(L,2)):continue
            assert len(set(sum(L,())))==6
            k=case(E,m,N,L);V[k]+=1
    assert roots=={False:352,True:24}
    assert tri=={'cycle':5408,'cut':192,0:1104,1:16,2:224}
    assert S=={'cycle':2864,'cut':24,0:3224,1:168,2:2104,None:224}
    assert U=={0:24,2:80,None:64}
    assert V=={2:8}
    print('PASS census: 6944 triple-feet; 8608 single leaves; conditional pair/triple 168/8')

def verify_high(n,G):
    assert len(G)==3*n//2 and Counter(v for e in G for v in e)==dict.fromkeys(range(n),3)
    assert R['connected'](n,G) and all(R['connected'](n,G-{e}) for e in G)
    F=tuple(C['cyclic_cubic_cuts'](n,tuple(sorted(G)),lo=1,hi=5))
    assert all(len(J)==5 and min(len(S),n-len(S))==5 for J,S in F)
    assert any(set(M['HAT']) in (set(S),set(range(n))-set(S)) for J,S in F)

def graph(data,pins,chi,buds,drop):
    Z={**dict(zip(M['W'],M['B'])),**{(a,b):c for a,b,c in data}}
    assert M['title'](M['cover'](44,Z,M['HAT']))==((1,4),(1,4))
    b,P=base(pins,chi)
    n,E,Q=B['absorb'](17,b,P,buds)
    assert tuple(sorted((v-12,u-4) for u,v in Z if u<12<=v<17))==pins
    assert tuple(tuple(sorted(u for u,v in Z if u<17 and v==17+i)) for i,L in enumerate(buds))==buds
    U=tuple(u for u,v in E if v>=n)
    T=tuple(range(44,44+len(U)));J=dict(zip(U,T))
    O={tuple(sorted((J.get(u,u),v))):x for (u,v),x in Z.items() if v>=n}
    wit=A['fixed'](n,E,len(T))
    plan=A['plan'](Q,wit,len(T),2);assert A['audit'](plan,n,E,len(T),Q,2)
    assert A['plan'](Q,wit,len(T),1) is None
    tips=tuple(next(e for e in O if a in e) for a in T)
    V,Y,q=A['execute'](plan,O,tips,T,M['pairwalk'],len(E))
    assert len(q)==drop
    U2=dict(zip(T,U))
    W={tuple(sorted((U2.get(u,u),U2.get(v,v)))):x for (u,v),x in V.items()}
    W.update({e:x for e,x in zip(E,Y) if e[1]<n})
    for j,(u,v) in enumerate(E):
        if v<n:continue
        y=next(x for x in tips[v-n] if x!=T[v-n])
        assert W[tuple(sorted((u,y)))]==Y[j]
    H=tuple(tuple(sorted((M['HAT'][i],M['HAT'][(i+1)%5]))) for i in range(5))
    G=set(Z)|set(H)
    assert set(W)==G
    verify_high(44,G)
    for u in range(44):
        L=tuple(m for e,m in W.items() if u in e)
        assert len(L)==3 and sum(L)==63 and all(m.bit_count()==2 for m in L) and all(not a&b for a,b in combinations(L,2))
    print('PASS real actual switches',q)

def no_leaves():
    # Geometry itself does not force a third cap edge or a shared outside vertex.
    Z={**dict(zip(M['W'],M['B'])),**{(a,b):c for a,b,c in R['D1']}}
    assert M['title'](M['cover'](44,Z,M['HAT']))==((1,4),(1,4))
    assert sum(u<12<=v<17 for u,v in Z)==2
    H=Counter(v for u,v in Z if u<17<=v)
    assert len(H)==9 and all(v==1 for v in H.values())
    F=M['collar'](44,Z)['double']['capped']
    verify_high(44,set(F))

def main():
    census()
    graph(D0,((0,0),(1,4)),(0,2,1),((5,9,15),),1)
    graph(D1,((0,0),(1,6)),(0,2,1),((5,15),(6,9),(7,11)),2)
    no_leaves()
if __name__=='__main__':main()

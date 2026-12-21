"""Cold check #934. Dependencies are exactly #933-check, A456, A457.
The default inputs are four embedded public graph6 rows; no network.
"""
from pathlib import Path
from runpy import run_path
from collections import Counter,defaultdict
from itertools import combinations

BASE=Path(__file__).parent
CHECK933="t-mathematics-2026-933-bf-pentagon-cross-seed-zh-check.py"
A456="t-tool-2026-bf-five-singletons.py"
A457="t-tool-2026-cubic-small-cycle-cuts.py"
BAD=b'_??W@E??GC?B????O@??aCG???y?A@O?A?A????iC??C?_?P??????OaG??????XA?_?????@G?E??????_K'
DONOR=b'_??Y?EO??CCAP??Bo@A?X????_GO????G@?G???{O??AG?@G??_????_?@????A@????G?O?@H????O???Ac'.replace(b'?X',b'?\x60',1)
BAD2=b'_?gW@eO?GCCAP????@??@_?GA?A????AC?O???OG?I???ACO?C????O_?OA????X????O??E?G?O??O??W?C'
CAP=(4,19,25,29,28)
REM={0,2,3,6,7,8,9,10,11,14,15,16,17,22,23,26,27}
DONOR_REM={0,1,3,4,5,6,7,8,9,10,11,12,13,14,15,22,23}
DONOR_CUT=((2,11),(8,17),(4,18),(7,20),(9,29))
PERM=(3,0,1,4,2)
CAP2=(18,19,25,28,29)
REM2={0,2,3,4,5,7,8,9,11,12,13,20,21,22,23,26,27}

def seam(G,S):
    return tuple(i for i,(u,v) in enumerate(G) if (u in S)!=(v in S))

def canon(u,v):return tuple(sorted((u,v)))

def normalize(t,G,C,S,J,G2,S2,J2,perm):
    W=sorted(set(range(t))-S);d={v:i for i,v in enumerate(W)}
    X=sorted(S2);h={v:i+len(W) for i,v in enumerate(X)}
    ext={canon(d[u],d[v]) for u,v in G if u in d and v in d}
    interior=[canon(h[u],h[v]) for u,v in G2 if u in h and v in h]
    def inner(G,j,D):
        u,v=G[j];return D[u if u in D else v]
    T=[canon(inner(G,j,d),inner(G2,J2[perm[i]],h)) for i,j in enumerate(J)]
    F=sorted(list(ext)+interior+T)
    return F,tuple(d[v] for v in C),ext,{q:i for i,q in enumerate(T)}

def divide(F,Cut,ext):
    """Return remote pole in local numbering, seam order retained."""
    q=1+max(max(e) for e in ext)
    assert all(u<q<=v for u,v in Cut)
    n=max(max(e) for e in F)+1-q
    ins=[(u-q,v-q) for u,v in F if min(u,v)>=q]
    pos=sorted(Cut,key=Cut.get)
    ends=[v-q for _,v in pos]
    return n,ins,ends,q

def bindings(base,n,internal,ends):
    """Build count/witness table for all normalized ordinary port patterns."""
    out={}
    for x,y in combinations(range(5),2):
        p=(x,y,*[i for i in range(5) if i not in (x,y)])
        E=internal+[(ends[j],n+i) for i,j in enumerate(p)]
        S=[]
        for c in base['exact'](E,n):
            final=tuple(c[len(internal)+p.index(i)] for i in range(5))
            S.append(c[:-5]+final)
        if S:out[(x,y)]=tuple(S)
    return out

def mini(G,S,C,J,menu):
    d={v:i for i,v in enumerate(sorted(set(range(32))-S))}
    ext={canon(d[u],d[v]) for u,v in G if u in d and v in d};q=len(d)
    w=next(i for i in range(5) if all(i not in e for e in menu))
    x=min(set(range(5))-{w})
    X={x,next(i for i in range(5) if i not in (x,w) and canon(x,i) not in menu)}
    T={}
    for i,j in enumerate(J):
        u,v=G[j];u=d[u if u in d else v]
        T[(u,q+(1 if i==w else 0 if i in X else 2))]=i
    return sorted(ext|set(T)|{(q,q+1),(q+1,q+2)}),tuple(d[x] for x in C),ext,T

def mark(base,A,case):
    F,C,ext,seam=case
    vv=sorted(set(v for e in F for v in e)-set(C));n=len(vv)
    n2,E=base['pole'](F,C,0);assert n==n2
    p=[C[2*i%5] for i in range(5)]
    def g(v):return vv[v] if v<n else p[v-n]
    ix=[];physical=[]
    for i,(u,v) in enumerate(E):
        q=canon(g(u),g(v));physical.append(q)
        if q in ext:ix.append((('E',q),i))
        elif q in seam:ix.append((('S',seam[q]),i))
    ix=tuple(i for t,i in sorted(ix))
    I=A['incidence'](n,E)
    L=A['seed_layers'](n,E,tuple(base['exact'](E,n)),I)
    groups=defaultdict(list)
    for j,Z in enumerate(L):
        for c in Z:
            i=j;d=c;P=[]
            for k in range(4):
                P.append(tuple(d[h] for h in ix));d=A['step'](n,E,d,i,I);i=(i+1)%5
            K=(j,P[0])
            r,z=A['canonical_prefix'](n,E,c,j,I)
            zz=A['step'](n,E,z,(j+2)%5,I)
            B=r[0]&r[2]&A['row'](zz,2)
            groups[K].append((tuple(P),tuple(B>>k&1 for k in ix),B))
    shadow={}
    for k,T in groups.items():
        assert all(p[:2]==T[0][:2] for p in T)
        shadow[k]=T[0][:2]
    return shadow,groups,n,E,L,physical

def orbit(A,n,E,L):
    rem=set((i,c) for i,Z in enumerate(L) for c in Z)
    I=A['incidence'](n,E); ans=[]
    while rem:
        root=min(rem);i,c=root;U=set();d=0
        while (i,c) in rem:
            rem.remove((i,c));d+=1
            U.update(A['_open'](n,E,c,i,I))
            i,c=(i+1)%5,A['step'](n,E,c,i,I)
        assert (i,c)==root
        ans.append((d,len(U)))
    return sorted(ans)

def full_star(base,A,case,mark_info):
    F,C,ext,seam=case
    _,_,n,E,L,phys=mark_info;w=A['solve'](n,E,L)
    assert w and w['method']=='open'
    X=w['labels'];base['verify_cover'](n,E,X)
    H=dict(zip(phys,X));hat=[canon(C[i-1],C[i]) for i in range(5)]
    add=[0]*5
    for r in range(6):
        need={C[2*i%5] for i in range(5) if not (X[-5+i]>>r&1)}
        Q=[q for q in combinations(range(5),len(need)//2)
           if len({u for j in q for u in hat[j]})==2*len(q)
           and {u for j in q for u in hat[j]}==need]
        assert len(Q)==1
        for e in Q[0]:add[e]|=1<<r
    H.update(zip(hat,add));assert set(H)==set(F)
    return H

def verify_full(F,labels):
    distinct=defaultdict(list)
    for (u,v),m in zip(F,labels):
        assert 0<=m<64 and m.bit_count()==2
        distinct[u].append(m);distinct[v].append(m)
    assert all(len(x)==3 and (x[0]|x[1]|x[2])==63 for x in distinct.values())

def lift_bad(A,T,case,small,labels,table,base):
    F,C,ext,seam=case
    n,inter,ports,q=divide(F,seam,ext)
    E=inter+[(v,n+i) for i,v in enumerate(ports)]
    pm=tuple(labels[e] for e,i in sorted(small[3].items(),key=lambda p:p[1]))
    masks=T['acyclic_lift'](n,E,tuple(table),pm,lambda x,y:table[(x,y)][0])
    inside={(u+q,v+q):m for (u,v),m in zip(inter,masks)}
    Q=[pm[seam[e]] if e in seam else labels[e] if e in ext else inside[e] for e in F]
    verify_full(F,Q)
    # A star relative to the studied pentagon: some lifted row uses every spoke.
    st=[e for e in F if (e[0] in C)!=(e[1] in C)]
    assert len(st)==5 and any(all(Q[F.index(e)]>>r&1 for e in st) for r in range(6))

def run_pair(base,A,T,G,C,S,H,Z,K=None,p=None):
    J=seam(G,S)
    bad=normalize(32,G,C,S,J,G,S,J,tuple(range(5)))
    nat=divide(bad[0],bad[3],bad[2]);B=bindings(base,*nat[:3])
    assert len(B)==4 and set(map(len,B.values()))=={6}
    check_routes(*nat[:3],B,{'incidence':A['incidence'],'routes':T['routes']})
    small=mini(G,S,C,J,tuple(B))
    assert len(small[0])==27
    badm=mark(base,A,bad);smallm=mark(base,A,small)
    assert badm[0]==smallm[0] and len(badm[0])==10
    assert sum(not any(b[1]) for b in badm[0].values())==4
    assert all(t[2] for L in badm[1].values() for t in L)
    assert orbit(A,badm[2],badm[3],badm[4])==[(30,43),(30,43)]
    assert next(T['cyclic_cubic_cuts'](32,bad[0],hi=4),None) is None
    assert next(T['cyclic_cubic_cuts'](32,bad[0],lo=5,hi=5,nonpentagonal=True),None)
    h=full_star(base,A,small,smallm);lift_bad(A,T,bad,small,h,B,base)
    if H is not None:
        good=normalize(32,G,C,S,J,H,Z,K,p)
        goodm=mark(base,A,good)
        assert goodm[0]==badm[0]
        n,inter,ends,_=divide(good[0],good[3],good[2])
        W=bindings(base,n,inter,ends)
        assert set(W)==set(B) and set(map(len,W.values()))=={3}
        check_routes(n,inter,ends,W,{'incidence':A['incidence'],'routes':T['routes']})
        assert sum(not z[2] for T0 in goodm[1].values() for z in T0)==4
        assert next(T['cyclic_cubic_cuts'](32,good[0],hi=4),None) is None
        assert next(T['cyclic_cubic_cuts'](32,good[0],lo=5,hi=5,nonpentagonal=True),None)
        assert base['cyclic_cut'](bad[0],32,4) is None
        assert base['cyclic_cut'](good[0],32,4) is None
        full_star(base,A,good,goodm)
        print('same-order matched exterior: 10 states, 4 externally clear; 0/6 vs 1/3 lifts for each clear state')
    print('32->18 BF lifting, both thirty-state orbits cover every one of the 43 pole edges')


def check_routes(n,ins,ends,T,A):
    E=ins+[(p,n+i) for i,p in enumerate(ends)]
    I=A['incidence'](n,E)
    for Z in T.values():
        for c in Z:
            for a,b in combinations(range(3),2):
                F=[i for i in range(5) if c[-5+i] in (a,b)]
                seen=set(); P=[]
                for i in F:
                    if i in seen:continue
                    u=n+i;j=I[u][0]
                    while 1:
                        v,w=E[j]
                        u=w if u==v else v
                        if u>=n:break
                        j=next(k for k in I[u] if k!=j and c[k] in (a,b))
                    q=u-n; assert q!=i
                    seen.update((i,q));P.append(canon(i,q))
                assert tuple(sorted(P))==A['routes'](T,c[-5:],a,b)

def optional_cohort(base,A,T,folder):
    from hashlib import sha256
    from random import Random
    for t,lines,digest,expected in [
      (34,19935,'6daacf6fbe9a8521b4e5d80d8442d79f84f71befa10efd576135150658107e7c',(147479,10,19910)),
      (36,180612,'fa01974050ef52a38ee37c501d1c916f9904cec60480410b7aeb2f50869fc910',(22866,2,4038))]:
        fn=Path(folder)/f'Generated_graphs.{t}.05.sn.cyc5.g6'
        raw=fn.read_bytes(); assert sha256(raw).hexdigest()==digest
        data=raw.strip().splitlines();assert len(data)==lines
        ix=list(range(1,lines+1)) if t==34 else Random(934).sample(range(1,lines+1),3000)
        if t==36:
            assert sha256(','.join(map(str,ix)).encode()).hexdigest()=='6a03a50c7dd78b2c76ab46c30c66b53089b0df2d1cb2a8f6dba8ae5057cd5129'
        N=Counter()
        for j in ix:
            v,G=base['graph6'](data[j-1]); assert v==t
            for C in base['cycles5'](G):
                n,E=base['pole'](G,C,0);I=A['incidence'](n,E);S=[];yes=False
                for c in base['exact'](E,n):
                    S.append(c);x=c
                    for i in range(5):
                        z=A['close_tail'](n,E,x,i,allow_cycles=False,I=I)
                        if z['rows'] is not None:yes=True;break
                        x=A['step'](n,E,x,i,I)
                    if yes:break
                if yes:N['open']+=1;continue
                if not S:N['light']+=1;continue
                L=A['seed_layers'](n,E,tuple(S),I)
                z=A['solve'](n,E,L,I=I)
                assert z and z['method']=='tail'
                assert next(T['cyclic_cubic_cuts'](t,G,lo=5,hi=5,nonpentagonal=True),None)
                base['verify_cover'](n,E,z['labels']);N['tail']+=1
                print('cohort exception',t,j,C,flush=True)
        assert tuple(N[k] for k in ('open','tail','light'))==expected,N
        print('cohort checked',t,len(ix),N,flush=True)

def main(folder=None):
    base=run_path(str(BASE/CHECK933));A=run_path(str(BASE/A456));T=run_path(str(BASE/A457))
    _,G=base['graph6'](BAD);_,H=base['graph6'](DONOR);_,G2=base['graph6'](BAD2)
    run_pair(base,A,T,G,CAP,REM,H,DONOR_REM,tuple(H.index(e) for e in DONOR_CUT),PERM)
    run_pair(base,A,T,G2,CAP2,REM2,None,None)
    print('author cold controls passed')
    if folder:optional_cohort(base,A,T,folder)

if __name__=='__main__':
    import sys
    main(sys.argv[1] if len(sys.argv)>1 else None)

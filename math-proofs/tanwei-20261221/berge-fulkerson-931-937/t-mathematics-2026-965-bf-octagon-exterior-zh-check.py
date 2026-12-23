"""#965 replay, using theorem-premise certificates rather than large cut search."""
from itertools import combinations,product,permutations
from pathlib import Path
from runpy import run_path
from collections import Counter
T=run_path(str(Path(__file__).with_name('t-tool-2026-bf-octagon-exterior.py')))
P=T['P'];C=T['T']

def structural(R,F):
    G,S,J,L=T['exterior'](F)
    E0=set(G.E);non=E0-set(J)
    B=R['B'];r,n=R['reserve'];assert r==G.n and n>=18 and n%6==0
    M=R['picked'];X=R['splices'];assert len(M)==len(J)==len(X)
    Q={v:set() for v in range(G.n)}
    for u,v in non:Q[u].add(v);Q[v].add(u)
    for u,v in J:assert not Q[u]&Q[v]
    for j in range(8):assert Q[S[j]]=={S[(j-1)%8],S[(j+1)%8]}
    _,U,V=P['components'](tuple(sorted(non)),range(len(non)))
    cyclic=[(C0,F0) for C0,F0 in zip(U,V) if len(F0)>=len(C0)]
    assert sorted((len(C0),len(F0)) for C0,F0 in cyclic)==[(8,8),(8,8)]
    assert next(C0 for C0,F0 in cyclic if 0 in C0) and all(0<=v<5+n*2+r for v in B['H'])
    N={v:set() for v in range(r,r+2*n)}
    def add(u,v):N[u].add(v);N[v].add(u)
    for i in range(n):
        add(r+i,r+(i+1)%n);add(r+n+i,r+n+(i+3)%n);add(r+i,r+n+i)
    picked={v:e for e in M.values() for v in e}
    assert len(picked)==2*len(M)
    for v,e in picked.items():
        F0=N[v]|set().union(*(N[u] for u in N[v]))
        assert not any(w in picked and picked[w]!=e for w in F0)
    final=R['G'].E
    for e,f in M.items():
        u,v=X[e]
        assert e not in final and f not in final and final[u,v]==3
        for a,b,w in zip(e,f,(u,v)):
            z=G.E[e]
            assert final[tuple(sorted((a,w)))]==z
            assert final[tuple(sorted((b,w)))]==60^z
    assert set(non)<=set(final)

def base_lock(R):
    B,Z,S=R['B'],R['A'],R['ring']
    N=T['test_routes'](R)
    K,=C['cycles'](B,Z)
    U=C['audit'](B,Z,(K,))
    assert U['status']=='cut_compatible_not_menu' and len(U['cut'])==8
    sockets={v:i for i,(u,v) in enumerate(B['L']) if v in S and u not in S}
    sockets.update({u:i for i,(u,v) in enumerate(B['L']) if u in S and v not in S})
    assert len(sockets)==8
    for a,L in R['labels'].items():
        assert U['contact_labels'][a]=={j:sockets[S[s]] for s,j in L.items()}
    return N,K

def mixed(R,K):
    B,Z=R['B'],R['A'];W=C['cycles'](B,Z)[K][0]
    q=(1<<2)|(1<<5)
    _,V,F=P['components'](B['L'],[i for i,m in enumerate(Z) if (m&q).bit_count()==1])
    O=[]
    for U,E in zip(V,F):
        if set(U)&set(B['H']):continue
        if sum((1 if Z[i]>>2&1 else -1) for i in set(E)&set(W))>=0:continue
        A=P['changed'](B,Z,((q,E),))
        H=C['audit'](B,A,(K,))
        O.append((H,A))
    return O

def main():
    counts=[]
    for F in C['perimeter_words'](2):
        R=T['build'](F)
        structural(R,F)
        n,K=base_lock(R);counts.append(n)
        if F in ((2,3,2,4,5,4,5,3),(2,3,4,5,4,5,2,3)):
            (Q,A),=mixed(R,K)
            kind='cap' if F[2]==2 else 'forbidden_35'
            assert Q['kind']==kind
            B=R['B']
            if kind=='cap':
                assert Counter(e for S in Q['six'] for e in S)==dict.fromkeys(B['E'],2)
                assert all(len(S)==n//2 and len({v for e in S for v in e})==n for S in Q['six'])
            else:
                # Regression: at the decisive state only a disjoint pair,
                # not every one of the four 1-vs-5 routes, is available.
                W=P['changed'](B,A,Q['closed_moves'])
                H=C['route_table'](B,W)
                assert 2<=sum(H[i,t][0][0]==4 for i,t in product((0,1),(2,3)))<4
    assert len(counts)==12
    print('PASS #965: 12 cyclic-5 physical constructions with exact four exterior bijections,'
          ' only hat 5-cut by structural certificate, mixed cap and [35] regression;',
          min(counts),max(counts))
if __name__=='__main__':main()

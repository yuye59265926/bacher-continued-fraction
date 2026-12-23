"""#968 independent replay: genuine cap rows, exact one-port formal
projection, preservation of witnessed moves, and physical bank linkage.
"""
from collections import Counter
from itertools import combinations,permutations
from pathlib import Path
from runpy import run_path
T=run_path(str(Path(__file__).with_name('t-tool-2026-bf-single-bridge-product.py')))
A=T['A']

def all_caps(C):
    W={}
    for F,L in C.items():
        (S,)=L
        for p in permutations(range(6)):
            G,V=T['relabel'](F,S,p)
            if G in W:assert W[G]==V
            W[G]=V
    Y={m:{} for m in A['MASKS']}
    for G,S in W.items():Y[T['connector'](G)][G]=S
    assert all(Y.values())
    return Y

def direct(n):
    """Independent rows via successive labelled legs, introducing new labels."""
    found=set()
    def run(V,k,par):
        if len(V)==n:
            if par==((1<<6)-1 if n%2 else 0):
                found.add(tuple(sorted(sum(1<<j for j,P in enumerate(V) if c in P) for c in range(6))))
            return
        for a,b in combinations(range(min(k+2,6)),2):
            if b==k+1 and a!=k:continue
            run(V+((a,b),),max(k,b+1),par^(1<<a)^(1<<b))
    run((),0,0)
    return found

def proof():
    M=A['menus']()
    C=T['cap_family']()
    assert len(C)==16
    assert set(T['TYPES'][F] for F in C).isdisjoint(M['XII'])
    for F,L in C.items():
        for i,P in enumerate(L[0]):
            for k in P:
                G,R=T['one_successor'](F,L[0],i,k,C)
                assert T['real_cap_profile'](G)==R
    caps=all_caps(C)
    D=direct(8)
    assert len(D)==119610
    direct_fibres={F:T['one_bridge_fibre'](F) for F in D}
    counts=[]
    for n,expected in (('IV',(10251,294)),('IX',(22915,858,739)),
                       ('XI',(30357,1290,1154)),('XII',(37440,1860))):
        X,S=T['closed5'](M[n]);X={F:L for F,L in X.items() if L}
        assert S==expected and set(T['TYPES'][F] for F in X)==M[n]
        L0=set();tested=0
        for F,L in X.items():
            x=T['connector'](F)
            for G,R in caps[x].items():
                U,V=T['splice'](F,L[0],G,R)
                assert T['split_minimal'](U,V)==(F,L[0],G,R)
                Q=tuple(sorted(U));L0.add(Q)
            G0,S0=min(caps[x].items())
            U,V=T['splice'](F,L[0],G0,S0)
            assert T['one_bridge_fibre'](U)==(T['TYPES'][F],None,False)
            for i,P in enumerate(V):
                for k in P:
                    f,l,g,r=T['splice_step'](F,L[0],G0,S0,i,k,X,C)
                    Q,Y=T['splice'](f,l,g,r)
                    assert Q==T['raw_switch'](U,i,k)
                    assert all(Y[j]==V[j] for j in T['EQ'][i])
                    assert T['one_bridge_fibre'](Q)==(T['TYPES'][tuple(sorted(f))],None,False)
                    tested+=1
        # Direct eight-row multiset enumeration did not construct products.
        D0={F for F,(a,b,seal) in direct_fibres.items() if a in M[n] and not seal}
        assert L0==D0
        counts.append((n,S,len(L0),tested))
    return counts

def topology():
    # Exterior octagon with alternating banks, plus two subdividers joined.
    E=tuple((i,(i+1)%8) for i in range(8) if i not in (0,4))
    E+=((0,8),(8,1),(4,9),(9,5),(8,9))
    U=tuple(range(10,14));V=tuple(range(14,18))
    E+=tuple((2*i,u) for i,u in enumerate(U))+tuple((2*i+1,v) for i,v in enumerate(V))
    cuts=[]
    for S in range(1<<10):
        U0=set(U)|{i for i in range(10) if S>>i&1}
        size=sum((a in U0)!=(b in U0) for a,b in E)
        assert size>=4
        if size==4:cuts.append(S)
    assert cuts==[0,(1<<10)-1]
    def go(W):
        N={u:set() for u in range(18) if u not in W}
        for a,b in E:
            if a in N and b in N:N[a].add(b);N[b].add(a)
        C=set(U);L=list(U)
        for u in L:
            for v in N[u]-C:C.add(v);L.append(v)
        return bool(set(V)&C)
    excepts=[]
    for k in range(5):
        for W in combinations(range(10),k):
            if not go(W):excepts.append(W)
    assert excepts==[(0,2,4,6),(1,3,5,7)]
    for W in ((),(8,),(9,)):
        F=T['bank_connection'](E,U,V,W);Q=F['paths']
        assert F['number']==4 and {q[0] for q in Q}==set(U) and {q[-1] for q in Q}==set(V)
        assert all(set(q).isdisjoint(W) for q in Q) and len({v for q in Q for v in q})==sum(map(len,Q))
        assert all((a,b) in E or (b,a) in E for q in Q for a,b in zip(q,q[1:]))
    bad=T['bank_connection'](E,U,V,(8,9))
    assert bad['number']>=3

def main():
    print('PASS #968:',proof())
    topology()
    print('PASS #968: bank cut/vertex-separator truth table and four actual routes after each interior deletion.')
if __name__=='__main__':main()

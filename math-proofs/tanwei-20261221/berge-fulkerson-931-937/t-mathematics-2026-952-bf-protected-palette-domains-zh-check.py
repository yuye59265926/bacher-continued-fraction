
"""#952 replay: exact protected orbits and physically overlapping mixed palettes.
No old main or search solver invoked.
"""
from pathlib import Path
from runpy import run_path
from collections import Counter
from itertools import product
def local(p):return run_path(str(Path(__file__).with_name(p)))
T=local('t-tool-2026-bf-protected-palette-domains.py')
B=T['B'];A=T['A']
X=local('t-mathematics-2026-951-bf-exterior-cycle-domain-zh-check.py')
Z=X['Z'];L=Z['L']
GOOD_SEED=(
    20,33,10,40,17,6,36,18,9,24,34,5,3,3,12,12,
    48,9,48,6,48,48,48,12,48,6,33,24,20,9,34,36,
    9,18,9,6,3,48,40,20,3,12,3,48,40,9,17,34,
    20,34,18,12,3,12,6,48,6,9,5,24,33,
)
LOCKED_SEED=(
    20,33,10,40,17,6,36,18,9,24,34,5,3,3,12,12,
    48,9,48,6,48,48,48,12,48,9,18,36,40,6,17,24,
    6,33,6,9,17,34,20,40,3,6,17,40,6,6,40,17,
    40,17,33,12,3,20,17,48,9,6,10,36,10,
)
COAL_FIRST=(
    24,6,33,36,10,17,34,17,12,9,36,18,3,20,40,17,
    12,12,34,3,48,48,48,12,48,12,3,48,48,9,6,34,
    12,17,3,12,6,40,34,20,9,6,17,40,9,3,48,9,
    9,40,20,6,17,6,6,48,3,48,6,17,40,
)
COAL_SECOND=(
    9,18,36,6,40,17,17,36,10,36,3,24,48,10,9,20,
    3,12,34,48,3,5,48,12,48,3,36,24,20,9,34,36,
    10,17,12,3,33,10,36,17,10,9,48,6,10,12,20,34,
    17,34,18,5,17,40,33,48,48,12,5,24,6,
)

def protect(E,F):
    return {i for i,(u,v) in enumerate(E) if u<12}|set(A['check'](E,F,L))

def true_move(E,F,step,P):
    assert step in set(T['closed_moves'](E,F,P))
    ans=T['change'](F,step)
    A['check'](E,ans,L)
    assert all(F[i]==ans[i] for i in P)
    return ans

def counts(E,F,G,P):
    full,V=T['orbit'](E,F,P);assert full
    # Independently verify no listed vertex has an outgoing move outside V.
    for Q in V:
        assert all(T['change'](Q,Q0) in V for Q0 in T['closed_moves'](E,Q,P))
    return Counter(A['exact'](E,Q,G,L,0,1)['state'] for Q in V),V

def neutral_check(E,F,P,expected):
    H=T['neutral_factors'](E,F,L,0,P)
    (u,ok,A0),(v,ok1,B0)=H
    assert u&v==0 and u|v==63 and ok and ok1 and (len(A0),len(B0))==expected
    V={tuple(a|b for a,b in zip(X,Y)) for X,Y in product(A0,B0)}
    for z in V:
        A['check'](E,z,L);assert all(F[i]==z[i] for i in P)
        for a,b,Q in T['closed_moves'](E,z,P):
            if bool(u>>a&1)==bool(u>>b&1):
                assert T['change'](z,(a,b,Q)) in V
    return V

def test_domains():
    E,Z0=Z['graph'](2);G=X['G']
    P=protect(E,Z0)
    assert len(P)==25  # 22 W edges/stubs + 5 cap stubs minus two overlaps
    for F in (GOOD_SEED,LOCKED_SEED):
        assert all(F[i]==Z0[i] for i in P)
        assert Z['view'](E,F)==((1,4),(1,4))
    assert Z['view'](E,G)==((2,4),(2,4))
    assert len({i for i,(u,v) in enumerate(E) if u<12})==22
    assert sum(u<12<=v<17 for u,v in E)==2
    F=GOOD_SEED
    old=A['exact'](E,F,G,L,0,1)
    assert old['state']=='odd'
    K0=T['static_domains'](E,F,G,L,0,1,P)
    assert len(K0)==8 and {q['state'] for q in K0.values()}=={'locked'}
    V1=neutral_check(E,F,P,(2,12))
    FF=true_move(E,F,(2,5,(28,30,38,39,41,43,44,47,48,49,53,54,58,60)),P)
    assert FF in V1
    R=A['exact'](E,FF,G,L,0,1)
    assert R['state']=='odd' and R['A']==old['A'] and R['R']==old['R']
    assert T['static_domains'](E,FF,G,L,0,1,P)[0,2]['state']=='forest_success'
    FFF=true_move(E,FF,(0,2,(29,30,31,32,56,57)),P)
    r=A['exact'](E,FFF,G,L,0,1);assert r['state']=='good'
    Z['full'](E,r['labels'],(1,2))
    c,V=counts(E,F,G,P);assert c=={'capacity':16,'odd':24,'good':8} and V1<=V.keys()
    D=neutral_check(E,LOCKED_SEED,P,(2,4))
    assert all(A['singleton'](E,z,L,0)==A['singleton'](E,LOCKED_SEED,L,0) for z in D)
    d,J=counts(E,LOCKED_SEED,G,P)
    assert d=={'odd':8} and D==J.keys() and not V.keys()&J.keys()
    assert not any(bool(a<2)!=bool(b<2) for z in J for a,b,_ in T['closed_moves'](E,z,P))

def test_coalition():
    E,F=Z['graph'](2);P=protect(E,COAL_FIRST)
    assert Z['view'](E,COAL_FIRST)==((1,4),(1,4))
    assert Z['view'](E,COAL_SECOND)==((2,4),(2,4))
    R=A['exact'](E,COAL_FIRST,COAL_SECOND,L,0,1)
    assert R['state']=='odd' and tuple(map(len,R['witness']))==(17,7)
    assert {r['state'] for r in T['static_domains'](E,COAL_FIRST,COAL_SECOND,L,0,1,P).values()}=={'locked'}
    K=(26,27,28,29,44,46,47,50);J=(41,43,46,53,54,60)
    assert set(K)&set(J)=={46}
    q=T['coalition'](E,COAL_FIRST,COAL_SECOND,L,0,1,((0,4,K),(1,5,J)),P)
    assert q['trace']==('odd','good') and q['state']=='good'
    D=q['aggregate'];assert D['forest_path'] and D['odd_counts']==(2,)
    assert tuple(len(V) for V,Q in D['delta_circuits'])==(12,)
    assert tuple(len(Q) for V,Q in q['resolved']['cycles'])==(28,)
    assert all(q['new'][i]==COAL_FIRST[i] for i in P)
    Z['full'](E,q['resolved']['labels'],(1,2))

def main():
    test_domains();test_coalition()
    print('PASS #952: equal protected pure W labels, actual 48/8 closed orbits; neutral unlock; mixed-palette XOR 17+7 to 28.')
if __name__=='__main__':main()

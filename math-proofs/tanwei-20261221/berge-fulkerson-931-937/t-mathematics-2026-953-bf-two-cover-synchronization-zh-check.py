
"""#953 replay: real synchronized source exchange and same-label odd-path obstruction."""
from pathlib import Path
from runpy import run_path
from itertools import product
from collections import Counter
from functools import lru_cache
def local(f):return run_path(str(Path(__file__).with_name(f)))
V=local('t-tool-2026-bf-two-cover-synchronization.py')
U=V['U'];A=V['A']
Q=local('t-mathematics-2026-952-bf-protected-palette-domains-zh-check.py')
Z=Q['Z'];X=Q['X'];L=Q['L']

def cases(E,F,G):
    P={i for i,(u,v) in enumerate(E) if u<12}|set(A['check'](E,F,L))
    a,R=U['orbit'](E,F,P);b,S=U['orbit'](E,G,P);assert a and b
    @lru_cache(None)
    def kind(x,y):return A['exact'](E,x,y,L,0,1)['state']
    stats=Counter(kind(x,y) for x,y in product(R,S))
    return P,R,S,stats,kind

def synchronized():
    E,_=Z['graph'](1);F=Z['LEFT_ODD'];G=Z['RIGHT']
    P,R,S,C,kind=cases(E,F,G)
    assert (len(R),len(S),C)==(78,28,{'capacity':2120,'odd':32,'good':32})
    K=(39,40,45,46,47,49,56,57);J=(27,28,33,34,40,47,48,57)
    N=V['capacity_instance'](E,F,G,L,0,1,(1,5),(0,3),P)
    V0=N['variables'];i=V0.index((0,1,5,K))+1;j=V0.index((1,0,3,J))+1
    cl=tuple(C for e,C in N['clauses'])
    e=E.index((23,37));h=E.index((33,37))
    assert (e,(-i,j)) in N['clauses'] and (h,(i,-j)) in N['clauses']
    assert all(w[i-1]==w[j-1] for w in product((0,1),repeat=len(V0)) if V['satisfies'](cl,w))
    assert V['sat'](len(V0),cl) is not None
    empty=(0,)*len(V0);b=tuple(int(k in (i,j)) for k in range(1,1+len(V0)))
    assert V['bundle_schedule'](cl,empty,b)==((i,j),)
    FF,GG,T=V['realize'](E,F,G,L,0,1,N,b)
    assert T['state']=='good' and tuple(len(c) for c,h in T['cycles'])==(12,16)
    assert A['exact'](E,FF,G,L,0,1)['witness']==((23,37),)
    assert A['exact'](E,F,GG,L,0,1)['witness']==((33,37),)
    Z['full'](E,T['labels'],(1,2))
    old=A['exact'](E,F,G,L,0,1)
    H=tuple((a^b)&1 for a,b in zip(old['R'],T['R']))
    assert tuple(len(c) for c,h in A['circuits'](E,H))==(5,5)
    # Complete input-orbit product, with only capacity-feasible one-cover steps.
    P0=[(F,G)];seen={P0[0]}
    for a,b in P0:
        q=( [(U['change'](a,k),b) for k in U['closed_moves'](E,a,P)]
            +[(a,U['change'](b,k)) for k in U['closed_moves'](E,b,P)] )
        for u,v in q:
            if kind(u,v)=='capacity' or (u,v) in seen:continue
            seen.add((u,v));P0.append((u,v))
    assert Counter(kind(a,b) for a,b in P0)=={'odd':32}
    assert (FF,GG) not in seen

def pinned():
    E,_=Z['graph'](2);F=Q['LOCKED_SEED'];G=X['G']
    P,R,S,C,kind=cases(E,F,G)
    assert (len(R),len(S),C)==(8,46,{'capacity':296,'odd':72})
    path=(36,8,3,7,1,9,10,11,40)
    w=V['odd_path_pin'](E,F,G,L,0,1,path,P)
    assert w and tuple(E[i] for i in w['blocks'])==((8,36),(11,40))
    assert E[w['closing']]==(36,40) and w['second_colors']==3
    assert len({A['singleton'](E,r,L,0)[w['closing']] for r in R})==1
    assert {A['singleton'](E,r,L,0)[w['closing']] for r in R}=={1}
    K={tuple(sorted((path[i-1],path[i]))) for i in range(len(path))}
    for f,g in product(R,S):
        r=A['exact'](E,f,g,L,0,1)
        if r['state']=='odd':
            Q0=[{tuple(sorted((p[i-1],p[i]))) for i in range(len(p))} for p in r['witness']]
            assert K in Q0
    assert len({A['singleton'](E,r,L,0) for r in R})==1
    assert len({A['singleton'](E,s,L,1) for s in S})==12
    assert A['singleton'](E,X['F'],L,0)[w['closing']]==1
    t=U['change'](X['F'],(0,2,(29,30,31,32,56,57)))
    assert A['singleton'](E,t,L,0)[w['closing']]==2 
    S0=A['exact'](E,t,G,L,0,1);assert S0['state']=='good'

def main():
    synchronized();pinned()
    print('PASS #953: genuine 2-SAT coflip, 32-state sequential-capacity trap, and W-fixed 9-cycle pin (8x46).')
if __name__=='__main__':main()


"""#950 author cold replay. A473 and source #947 graph; no solver, no old main."""
from pathlib import Path
from runpy import run_path
from collections import Counter
from itertools import combinations
def local(p):return run_path(str(Path(__file__).with_name(p)))
A=local('t-tool-2026-bf-cross-cover-twin-residual.py')
X=local('t-mathematics-2026-947-bf-fixed-octupole-collar-zh-check.py')
M=X['A'];L=M['HAT']
LEFT_GOOD=(
    24,34,5,36,10,17,36,17,10,9,20,34,3,18,12,33,
    24,10,36,5,48,48,12,48,48,10,5,18,12,34,17,12,
    12,34,17,6,40,17,17,12,33,18,33,33,24,6,33,34,
    17,12,6,40,17,5,10,18,40,6,34,24,5,
)
LEFT_ODD=(
    20,9,34,40,18,5,5,48,10,34,12,17,3,24,6,33,
    12,10,48,5,48,48,12,48,48,9,6,24,6,40,18,5,
    6,48,9,18,36,9,17,6,33,17,40,33,12,18,33,48,
    9,6,6,40,9,9,6,18,36,18,33,24,6,
)
RIGHT=(
    10,5,48,5,24,34,6,40,17,48,5,10,48,9,18,34,
    5,24,5,36,3,10,48,12,48,17,36,24,5,33,6,24,
    48,10,5,6,24,33,12,34,5,10,5,9,48,10,48,24,
    33,6,34,17,48,5,10,34,20,10,9,20,34,
)
OTHER25=(
    12,18,33,3,48,12,10,33,20,33,6,24,48,20,12,9,
    6,48,3,3,12,40,48,48,3,5,18,20,34,33,10,20,
    48,9,6,48,10,5,18,33,10,5,10,10,5,48,9,24,
    5,34,5,40,20,20,40,33,10,48,5,48,10,
)
KEEP_W=(
    20,33,10,40,17,6,36,18,9,24,34,5,3,3,12,12,
    48,9,48,6,48,48,48,12,48,9,18,36,36,10,17,20,
    10,33,6,9,17,34,24,33,6,3,20,40,10,6,36,24,
    36,24,33,9,3,20,17,48,5,10,3,36,10,
)
CROSS_W=(
    12,18,33,3,48,12,10,36,17,33,6,24,48,20,9,9,
    6,48,3,12,3,34,48,12,48,9,48,6,9,48,6,9,
    20,34,6,9,34,20,34,24,5,20,33,10,20,6,10,33,
    9,33,6,10,48,5,33,48,9,48,24,6,24,
)
def graph(j):
    O=X['replay'](j,X['D'+str(j)])
    E=tuple(sorted(O))
    return E,tuple(O[e] for e in E)

def view(E,Z):
    p=A['check'](E,Z,L)
    return M['title'](tuple(Z[i] for i in p))

def full(E,Z,want):
    assert view(E,Z)==(want,want)
    F=M['cap_fill'](44,dict(zip(E,Z)),L)
    Hat={tuple(sorted((L[i],L[(i+1)%5]))) for i in range(5)}
    assert F.keys()==set(E)|Hat
    assert Counter(v for e in F for v in e)==dict.fromkeys(range(44),3)
    for v in range(44):
        W=tuple(q for e,q in F.items() if v in e)
        assert len(W)==3 and sum(W)==63 and all(q.bit_count()==2 for q in W) and all(not a&b for a,b in combinations(W,2))

def reject(E,Z,j,k):
    n=A['obstruction'](E,Z,L,j,k);assert n and n['kind']=='vertex'
    p=A['check'](E,Z,L)
    C=A['singleton'](E,Z,L,j)
    lo=[0]*len(E);hi=[2-c for c in C]
    for i,e in enumerate(p):
        v=2*(i==k);assert v<=hi[e];lo[e]=hi[e]=v
    for v,h,l,u in n['trace']:
        I=tuple(i for i,e in enumerate(E) if v in e and i!=h)
        assert v not in L and v in E[h] and len(I)==2
        assert l==max(lo[h],2-sum(hi[i] for i in I))
        assert u==min(hi[h],2-sum(lo[i] for i in I))
        lo[h]=l;hi[h]=u
    assert (tuple(lo),tuple(hi))==(n['low'],n['high'])
    J=tuple(i for i,e in enumerate(E) if n['vertex'] in e)
    assert sum(lo[i] for i in J)>2 or sum(hi[i] for i in J)<2

def main():
    E,Z=graph(1)
    assert tuple(view(E,a) for a in (LEFT_GOOD,LEFT_ODD,RIGHT,Z,OTHER25))==(((1,3),(1,3)),)*2+(((2,4),(2,4)),((1,4),(1,4)),((2,5),(2,5)))
    zero=Counter(v for u,v in E if u<17<=v)
    assert len(zero)==9 and max(zero.values())==1
    S=A['exact'](E,LEFT_GOOD,RIGHT,L,0,1);T=A['exact'](E,LEFT_ODD,RIGHT,L,0,1)
    assert S['state']=='good' and T['state']=='odd'
    assert A['no_double_test'](E,LEFT_GOOD,RIGHT,L,0,1)
    assert not A['no_double_test'](E,LEFT_ODD,RIGHT,L,0,1)
    assert tuple(map(len,T['witness']))==(9,13)
    assert tuple(len(c) for c,d in S['cycles'])==(24,)
    assert tuple(len(c) for c,d in A['circuits'](E,tuple(a^b for a,b in zip(S['A'],T['A']))))==(14,)
    assert S['B']==T['B']
    full(E,S['labels'],(1,2))
    for j in (1,2):
        E,Z=graph(j)
        for a,b in ((0,1),(0,4),(3,2),(3,4)):reject(E,Z,a,b)
    assert sum(u<12<=v<17 for u,v in E)==2
    assert view(E,KEEP_W)==((1,4),(1,4)) and view(E,CROSS_W)==((2,4),(2,4))
    assert all(a==b for (u,v),a,b in zip(E,Z,KEEP_W) if u<12)
    assert any(a!=b for (u,v),a,b in zip(E,Z,KEEP_W) if u>=12)
    S=A['exact'](E,KEEP_W,CROSS_W,L,0,1);assert S['state']=='good'
    full(E,S['labels'],(1,2))
    print('PASS #950: common-source 9+13 to 24 via one support 14-cycle; planted-W cross-cap; old seeds reject by eight real degree traces')
if __name__=='__main__':main()

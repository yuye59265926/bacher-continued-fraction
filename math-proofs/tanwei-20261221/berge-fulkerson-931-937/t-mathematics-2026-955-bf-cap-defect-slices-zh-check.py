"""#955 cold replay: A478, A477, A457 as same-directory files; stdlib only."""
from collections import Counter
from pathlib import Path
from runpy import run_path
from itertools import combinations,product
def local(f):return run_path(str(Path(__file__).with_name(f)))
T=local('t-tool-2026-bf-cap-defect-slices.py')
A=T['A'];C=local('t-tool-2026-cubic-small-cycle-cuts.py')
E=T['edge']

def gp(n):return tuple(sorted({E(i,(i+1)%n) for i in range(n)}|{E(i,i+n) for i in range(n)}|{E(i+n,(i+2)%n+n) for i in range(n)}))
def rows(G,b):return tuple(tuple(e for i,e in enumerate(G) if m>>i&1) for m in b)
def cover(G,R):
    V={v for e in G for v in e}
    assert len(R)==6 and Counter(e for Q in R for e in Q)==dict.fromkeys(G,2)
    assert all(2*len(Q)==len(V) and {u for e in Q for u in e}==V for Q in R)
def replay(G,B,W):cover(G,(B['M'],B['N'])+W)
def high(n,G):
    assert not tuple(C['cyclic_cubic_cuts'](n,G,hi=4))
    assert not tuple(C['cyclic_cubic_cuts'](n,G,nonpentagonal=True))
    assert tuple(C['cyclic_cubic_cuts'](n,G,lo=5))
def dual(B,k,w):
    assert w['kind']=='dual'
    rows,n,act=T['slice_system'](B,k)
    a=b=0
    for i in w['witness']:
        x,y=rows[i];a^=x;b^=y
    assert (a,b)==(0,1)

def smallest():
    G=gp(5);H=tuple(range(5));high(10,G)
    def pm(V):
        if not V:yield ();return
        u=min(V)
        for e in G:
            if u in e and (v:=sum(e)-u) in V:
                for z in pm(V-{u,v}):yield (e,)+z
    R=tuple(pm(set(range(10))));cover(G,R)
    for i in H:
        p=E(i,i+5)
        assert sum(tuple(e for e in m if e[0]<5<=e[1])==(p,) for m in R)==1
    for x,y in combinations(H,2):
        if (x-y)%5 not in (2,3):continue
        inner={5,6,7,8,9}
        def singleton(k):
            u,=pm(inner-{k+5})
            return (E(k,k+5),)+u
        U,V=singleton(x),singleton(y)
        W=(E(x+5,y+5),)+tuple(E(k,k+5) for k in H if k not in (x,y))
        B=T['seed'](G,H,x,y,(U,U,V,V,W,W))
        assert not B['D']['C'] and tuple(map(len,B['odd']))==(5,5) and B['M']==B['N']
        assert T['search'](B)['kind']=='odd_cycle'
        B=T['seed'](G,H,y,x,(V,V,U,U,W,W))
        assert not B['D']['C'] and B['M']==B['N']

def one_cycle():
    G=gp(9);H=(0,1,2,11,9);high(18,G)
    F=rows(G,(25364624,100699408,5460096,39895808,27796002,68695074))
    # Same real [24] source: one singleton port passes; the other
    # needs changes outside every permitted two-direction slice.
    B=T['seed'](G,H,1,3,F)
    assert tuple(map(len,B['D']['C']))==(10,) and B['delta']==(1,0,0,0,1)
    assert A['complete'](B['D'],B['d']) is None
    W=T['search'](B);assert W['kind']=='cover';replay(G,B,W['four'])
    assert W['frozen'] in (2,3) and B['d']==(1,3,1,3,1)
    B=T['seed'](G,H,3,1,F[2:4]+F[:2]+F[4:])
    J,q=A['interlacement'](B['D'])
    assert tuple(map(len,B['D']['C']))==(10,) and B['delta']==(1,0,0,1,0)
    assert q==(1,0,1,0,0)
    for k in (1,2,3):dual(B,k,T['repair'](B,k))
    assert T['search'](B)['kind']=='outside_slices'
    w=(1,2,3,2,3)
    assert A['count_parity'](J,w)==q
    replay(G,B,A['complete'](B['D'],w))
    # Alternate real [13] source on that VERY graph: the fixed pair does
    # not extend at all. Two defect paths are isolated chord vertices.
    R=rows(G,(52437762,2184450,51520032,1266720,80251024,80251024))
    B=T['seed'](G,H,0,2,R)
    assert tuple(map(len,B['D']['C']))==(8,) and not B['odd']
    assert A['interlacement'](B['D'])==(((1,2),),(1,0,0,1))

def two_cycles():
    G=gp(14);H=(0,1,2,16,14);high(28,G)
    R=rows(G,(25993480336,824837362960,1320753334400,1758824899328,2252187378210,2612959695906))
    B=T['seed'](G,H,1,3,R)
    assert tuple(map(len,B['D']['C']))==(8,8) and not B['odd']
    assert B['delta']==(1,0,0,0,0,1,0,0) and B['d']==(1,3,3,3,1,1,3,1)
    assert B['D']['P'][0]==(3,2,1,0,13,12,11) and B['D']['P'][5]==(18,16,14,26,24)
    assert A['complete'](B['D'],B['d']) is None
    W=T['repair'](B,2)
    assert W['kind']=='cover' and W['d']==(1,3,1,3,3,1,1,3)
    replay(G,B,W['four'])
    # Exactly all four induced single-circuit pairs in the two-cycle phase
    # cube, not all perfect matchings of G or all sources realizing [24].
    U=tuple({E(Q[i-1],u) for i,u in enumerate(Q)} for Q in B['D']['C'])
    tab={}
    for x in product((0,1),repeat=2):
        P=set(B['M'])^(U[0] if x[0] else set())^(U[1] if x[1] else set())
        for j in (0,1):
            if x[j]:continue
            D=A['model'](G,P,P^U[j])
            assert not D['N'] and len(D['C'])==1
            J,q=A['interlacement'](D)
            assert any(q[i] and all(i not in e for e in J) for i in range(len(q)))
            tab[x,j]=J,q
    assert tab=={((0,0),0):(((0,1),),(0,0,1,1)),((0,0),1):(((1,3),),(1,0,1,0)),
                 ((0,1),0):(((1,3),),(1,0,1,0)),((1,0),1):(((0,1),),(0,0,1,1))}

def main():
    smallest();one_cycle();two_cycles()
    print('PASS #955: Petersen all five pure loops/no distinct same-port seed; 18-point slice pass/method limit and actual negative seed; 28-point two circuits mend, all four one-circuit phase subpairs fail.')
if __name__=='__main__':main()

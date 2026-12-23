"""#964 author replay. A487 -> A485 -> A480; imports only the frozen
36-vertex edge/profile datum from #963 (transitive A486; no old main).
"""
from collections import Counter
from itertools import product,permutations
from pathlib import Path
from runpy import run_path
def local(n):return run_path(str(Path(__file__).with_name(n)))
T=local('t-tool-2026-bf-complement-cut.py');A=T['A'];P=T['P']

def boundary():
    n=0
    for z,t,r,s in product((4,5),(2,3),(2,4,5),(2,4,5)):
        F=list(P['AB'])
        for p,W in (((1<<0)|(1<<z),(3,r)),((1<<1)|(1<<t),(1,s))):
            for j in W:F[j-1]^=p
        assert (A['cap'](tuple(F)) is not None)==(r!=4 and s!=5)
        n+=1
    for t,u in ((2,3),(3,2)):
        F=list(P['AB'])
        for p in ((1<<0)|(1<<t),(1<<1)|(1<<u)):
            for j in (1,5):F[j-1]^=p
        assert A['type5'](tuple(F))==((3,5),(3,5)) and A['cap'](tuple(F)) is None
    return n

def perimeter():
    W=tuple(T['perimeter_words'](2))
    assert len(W)==len(set(W))==12
    for t in (2,3):
        s=5-t
        for n in (4,6,8):
            L=set()
            for tail in product(range(2,6),repeat=n-3):
                F=(t,s)+tail+(s,)
                if any(a==b for a,b in zip(F,F[-1:]+F[:-1])):continue
                M=T['perimeter_cut_masks'](F)
                if min(sum(z>>a&1 for z in M) for a in range(2,6))>=4:L.add(F)
            assert L==(set(T['perimeter_words'](t)) if n==8 else set())
    C=Counter()
    for F in W:
        M=T['perimeter_cut_masks'](F)
        C[(M.count(12),M.count(20),M.count(36))]+=1
        for r in range(2,6):
            port=tuple(i for i,z in enumerate(M) if z>>r&1)
            assert len(port)==4
            def linked(h):
                E=tuple((i,(i+1)%8) for i,z in enumerate(F)
                        if (i%2==h)!=(z==r))
                _,V,_=P['components'](E,range(len(E)))
                return frozenset(tuple(sorted(set(S)&set(port))) for S in V if set(S)&set(port))
            m0,m1=linked(0),linked(1)
            s0,s1,s2,s3=port
            a=frozenset(((s0,s1),(s2,s3)))
            b=frozenset(((s0,s3),(s1,s2)))
            assert {m0,m1}=={a,b}
            if r>=4:
                assert {0,1} in tuple(map(set,m0))
            for L in permutations((1,2,4,5) if r<=3 else (2,3,4,5)):
                D=dict(zip(port,L))
                R=tuple(frozenset(tuple(sorted((D[u],D[v]))) for u,v in m) for m in (m0,m1))
                X=frozenset((tuple(sorted((L[0],L[2]))),tuple(sorted((L[1],L[3])))))
                assert len(set(R+(X,)))==3
    assert C=={(3,1,0):2,(3,0,1):2,(2,1,1):6,(2,0,2):1,(2,2,0):1}
    return len(W)

def actual_cut():
    H=local('t-mathematics-2026-963-bf-coupled-socket-kempe-zh-check.py')
    E,Z=H['H36'];B=A['geometry'](tuple(map(tuple,E)),range(5))
    assert T['protected_block'](B,Z,4,3)==(7,15)
    R=T['audit'](B,Z,(7,))
    assert len(T['cycles'](B,Z)[7][0])==10
    assert R['old_good']==R['complement_good']==(4,5)
    assert len(R['cut'])==6 and tuple(map(len,R['sockets'].values()))==(2,2,4,4)
    assert R['deficient']==(2,3) and R['altered']==(4,5)
    assert R['kind']=='cap' and R['boundary']==(10,20,33,3,3)
    F=P['changed'](B,Z,R['closed_moves']+R['open_moves'])
    assert tuple(F[i] for i in B['P'])==R['boundary']
    assert Counter(e for S in R['six'] for e in S)==dict.fromkeys(B['E'],2)
    assert all(len(S)==18 and len(set(v for e in S for v in e))==36 for S in R['six'])
    # Empty complement-preserving hypothesis is not inferred just from a tiny cut.
    U=T['audit'](B,Z,())
    assert U['status']=='premise_absent' and not U['cut']

def main():
    n=boundary();w=perimeter();actual_cut()
    print('PASS #964: %d actual-cap table cells, %d local octagon words, and the 10-cycle / 6-cut common-phase witness.'%(n,w))
if __name__=='__main__':main()

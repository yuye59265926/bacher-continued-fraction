"""#960 author replay: proof case tables plus the existing #958 crossed tree.
Uses the data-only constant in #959 check; no older main is executed.
"""
from collections import Counter
from itertools import combinations,product
from pathlib import Path
from runpy import run_path
def local(f):return run_path(str(Path(__file__).with_name(f)))
Q=local('t-tool-2026-bf-two-rotation-carrier-geometry.py')
H=Q['H'];T=Q['T'];A=Q['A']
DATA=local('t-mathematics-2026-959-bf-single-rotation-carrier-zh-check.py')['DATA']

def parities():
    pairs=tuple(combinations(range(3),2))
    for U,V in product(pairs,repeat=2):
        centres=Counter(U+V)
        patA=tuple(a for a in range(3) if centres[a]%2)
        patC=tuple(a for a in range(3) if ((3,2,1)[a]-centres[a])%2)
        if U==V:
            assert patA==() and patC==(0,2)
        else:
            k,=set(U)&set(V)
            assert len(patA)==2 and k not in patA
            assert patC==((0,1),(),(1,2))[k]
    # At foot centre C and common centre B, a branchless B carrier
    # has exactly weights 15,29 for its two rotating incidences.
    W=tuple(w for w in range(1,64) if w.bit_count() in (2,4))
    for x,y in product(W,repeat=2):
        if x^y!=18:continue
        B=Counter((15,29,x,y))
        if any(B[z]%2 for z in B):continue
        assert {x,y}=={15,29}
        for u,v in product(W,repeat=2):
            if u^v!=y:continue
            S=Counter((51,51,18,x,u,v))
            if all(S[z]%2==0 for z in S):assert {u,v}=={18,x}

def check_existing():
    for t,(E,S) in enumerate(DATA):
        B=A['geometry'](tuple(tuple(e) for e in E),range(5));M=T['decompose'](B,S)
        N=tuple(Q['network'](M,i) for i in range(3))
        W=Q['uniform'](M,0,N[0])
        assert (W is None)==bool(t)
        if not t:
            assert len(W)==6 and Counter(e for R in W for e in R)==dict.fromkeys(B['E'],2)
        R=Q['crossed_tree'](M)
        if not t:assert R is None
        else:
            assert R['pin']==2 and R['boundary']==(12,48,17,3,17)
            assert R['six'] is None and len(R['paths'][0])>0 and len(R['paths'][1])>0
    goal=(12,34,3,3,17)
    assert A['type5'](goal)==((1,2),(1,5)) and A['cap'](goal) is not None

def main():
    parities();check_existing()
    print('PASS #960: independent two-rotation terminal-parity table; actual disjoint Kempe paths and surviving pin-2 orientation on frozen input.')
if __name__=='__main__':main()

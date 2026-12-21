"""#961 author replay. Static cap table and only the new path-license test
on the already frozen #958/#959 44-point input; no old checks run."""
from itertools import combinations,product
from pathlib import Path
from runpy import run_path
def local(f):return run_path(str(Path(__file__).with_name(f)))
V=local('t-tool-2026-bf-crossed-tree-recolour.py')
T=V['T'];A=V['A']
DATA=local('t-mathematics-2026-959-bf-single-rotation-carrier-zh-check.py')['DATA']

def gates():
    P=tuple((1<<i)|(1<<j) for i,j in combinations(range(6),2))
    D={(1,3),(1,4),(2,4),(2,5),(3,5)}
    XI={tuple(sorted((a,b))) for a,b in combinations(tuple(combinations(range(1,6),2)),2) if a in D or b in D}|{(q,q) for q in D-{(3,5)}}
    p={}
    for x,y,z in product(P,repeat=3):
        Q=(12,x,y,3,z)
        if 12^x^y^3^z!=63:continue
        b=A['cap'](Q) is not None
        assert b==(A['type5'](Q) not in XI)
        if not b:continue
        u=3^z;w=48^y
        assert 3^u^w==x
        p[u,w]=Q
    assert len(p)==40
    for r in (6,10,20,24):
        L={(u&~18,(u^w)&~51,w&~51,w&~33) for u,w in p if not w&r}
        def le(a,b):return all(x&~y==0 for x,y in zip(a,b))
        small={a for a in L if not any(b!=a and le(b,a) for b in L)}
        expect={(4,4,0,0),(8,8,0,0)}
        if r&2:
            t=12^(r&12)
            expect.add((0,t,t,16|t))
        assert small==expect
    assert p[6,33]==(12,36,17,3,5) and p[10,33]==(12,40,17,3,9)
    assert A['type5'](p[6,33])==((1,2),(3,4))

def frozen():
    E,S=DATA[1]
    B=A['geometry'](tuple(tuple(e) for e in E),range(5))
    M=T['T']['decompose'](B,S)
    K=V['arch'](M)
    assert tuple(len(Q) for Q in K['paths'])==(8,1,2,1)
    assert K['L']==(19,63,51,63) and K['r']==20
    assert V['solve'](K) is None and V['reference'](K)==()

def main():
    gates();frozen()
    print('PASS #961: exact frozen-tree cap table, and independent physical licenses in the prior pin-2 tree.')
if __name__=='__main__':main()

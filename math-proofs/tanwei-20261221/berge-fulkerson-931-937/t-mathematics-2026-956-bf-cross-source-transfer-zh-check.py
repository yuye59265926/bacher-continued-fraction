"""#956 author replay. New GP(12,2) fixture, no older real graph is run."""
from collections import Counter
from pathlib import Path
from runpy import run_path
from itertools import combinations,product
def local(n):return run_path(str(Path(__file__).with_name(n)))
T=local('t-tool-2026-bf-cross-source-transfer.py')
A=local('t-tool-2026-bf-cap-defect-slices.py')
C=local('t-tool-2026-cubic-small-cycle-cuts.py')
e=T['edge']

def gp(n):
    return tuple(sorted({e(i,(i+1)%n) for i in range(n)}|{e(i,i+n) for i in range(n)}|{e(i+n,(i+2)%n+n) for i in range(n)}))

def decode(E,Q):return tuple(tuple(e for i,e in enumerate(E) if w>>i&1) for w in Q)

def verify(E,F):
    V={v for e in E for v in e}
    assert len(F)==6 and Counter(e for Q in F for e in Q)==dict.fromkeys(E,2)
    for Q in F:assert len(Q)*2==len(V) and {u for e in Q for u in e}==V

def table():
    # Literal XI Appendix: possible paired outcomes at each leaf singleton.
    # This checks only the argument's two 3-by-3 unordered tables; it is not
    # the complete MMT menu or a re-run of the published fixed point.
    for x,y,z,N in ((3,1,5,(2,4)),(5,2,3,(1,4))):
        L=tuple(N)+(z,)
        approved=frozenset(frozenset((e(x,v),e(x,z))) for v in N)
        actual={(p,q) for p,q in product(L,repeat=2)
                if p!=q and frozenset((e(x,p),e(x,q))) in approved}
        assert actual=={(z,n) for n in N}|{(n,z) for n in N}

def fixture():
    G=gp(12);H=(2,1,0,12,14);x=2;y=0;n=1;s=(3,4)
    assert not tuple(C['cyclic_cubic_cuts'](24,G,hi=4))
    assert not tuple(C['cyclic_cubic_cuts'](24,G,nonpentagonal=True))
    assert tuple(C['cyclic_cubic_cuts'](24,G,lo=5))
    X=(1750403202,25904600322)
    Y=(3302236704,51609031712,13732710544,41106416400)
    P=(41106416400,41173525024,27389364368,81089568)
    N=(13732710544,41173525024,3235128080,51609031712)
    F,Fp,Fn=[decode(G,X+S) for S in (Y,P,N)]
    B=A['seed'](G,H,x,y,F)
    assert tuple(map(len,B['D']['C']))==(8,8) and not B['odd']
    assert B['D']['P'] and sum(B['delta'])==2
    for k in (1,2,3):assert A['repair'](B,k)['kind']=='dual'
    Bp,Bn=(T['prepare'](G,H,x,F,Z) for Z in (Fp,Fn))
    p=Bp['ports']
    assert tuple(Bp['Z'][k] for k in p)==(3,12,0,12,12)
    assert tuple(Bp['W'][k] for k in p)==tuple(Bn['W'][k] for k in p)==(10,5,0,3,3)
    assert {(a,b):T['routes'](Bp['L'],H,F,a,b) for a,b in product((2,3),(4,5))}=={
        (2,4):((0,4),(1,3)),(3,4):((0,4),(1,3)),(2,5):((0,1),(3,4)),(3,5):((0,1),(3,4))}
    for M in (Bp,Bn):
        assert T['seal'](M,set()) is None and T['seal'](M,set(M['root'])) is None
    assert all(T['contact'](Bp,i,j) is None for i,j in product((y,n),s))
    assert T['contact'](Bp,*s) and T['contact'](Bp,y,n)
    check=T['contact'](Bn,y,s[0])
    assert check
    for a,b,v,c in check:
        i,j=map(Bn['L'].index,(a,b))
        assert v in a and v in b
        assert ((Bn['Z'][i]>>c&1)==(Bn['W'][j]>>c&1)==1 or
                (Bn['W'][i]>>c&1)==(Bn['Z'][j]>>c&1)==1)
    assert T['search'](Bn) is None
    # All four residual renamings preserving the prescribed majority set Y.
    labels=((2,3,4,5),(3,2,4,5),(2,3,5,4),(3,2,5,4))
    ok=lambda Q:tuple(T['search'](T['prepare'](G,H,x,F,Q[:2]+tuple(Q[i] for i in j))) is not None for j in labels)
    assert ok(Fp)==(True,True,False,False) and ok(Fn)==(False,False,False,False)
    R=T['search'](Bp)
    assert R['port_masks']==(3,12,0,3,3)
    verify(G,R['six'])

def main():
    table();fixture()
    print('PASS #956: literal-XI leaf route gate; new 24-point physical cross-source repair, and same-boundary negative transfer component.')
if __name__=='__main__':main()

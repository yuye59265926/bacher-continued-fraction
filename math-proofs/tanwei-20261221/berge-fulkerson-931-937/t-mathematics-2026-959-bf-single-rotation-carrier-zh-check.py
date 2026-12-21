"""#959: existing #958 30/44 physical profiles, only new carrier tests.
The copied edge/profile input itself is unchanged; no #958 checks are run.
"""
from collections import Counter
from pathlib import Path
from runpy import run_path
from itertools import product
def local(f):return run_path(str(Path(__file__).with_name(f)))
H=local('t-tool-2026-bf-single-rotation-carrier.py')
T=H['T'];A=H['A']
AL=H['AL'];GOAL=H['GOAL'];ALT=H['ALT']
DATA=[[[[0,1],[0,4],[0,15],[1,2],[1,19],[2,3],[2,21],[3,4],[3,18],[4,5],[5,6],[5,8],[6,7],[6,11],[7,12],[7,16],[8,9],[8,24],[9,10],[9,19],[10,11],[10,22],[11,17],[12,13],[12,28],[13,14],[13,26],[14,15],[14,29],[15,24],[16,17],[16,27],[17,18],[18,23],[19,20],[20,21],[20,29],[21,26],[22,23],[22,27],[23,29],[24,28],[25,26],[25,27],[25,28]],[[12,3,48,3,3,12,48,3,48,12,48,3,12,48,12,3,12,12,3,48,12,48,3,48,48,3,12,48,12,48,3,12,12,48,3,3,3,3,48,12],[3,48,3,3,12,17,34,12,34,3,48,17,12,34,12,17,12,12,12,48,3,48,12,48,48,3,12,48,12,3,48,12,12,48,3,3,3,3,48,12],[12,48,3,17,17,12,34,17,34,12,34,17,12,34,12,17,12,12,3,48,12,48,3,48,48,17,12,34,12,3,48,12,12,48,3,3,3,3,48,12]]],[[[0,1],[0,4],[0,26],[1,2],[1,8],[2,3],[2,22],[3,4],[3,29],[4,5],[5,6],[5,10],[6,7],[6,16],[7,23],[7,27],[8,9],[8,15],[9,21],[9,22],[10,11],[10,32],[11,12],[11,19],[12,13],[12,38],[13,14],[13,21],[14,15],[14,18],[15,42],[16,17],[16,37],[17,18],[17,40],[18,19],[19,20],[20,21],[20,39],[22,36],[23,24],[23,34],[24,25],[24,31],[25,26],[25,37],[26,35],[27,28],[27,33],[28,29],[28,35],[29,31],[30,34],[30,36],[30,39],[31,43],[32,33],[32,40],[33,41],[34,37],[35,36],[38,40],[38,42],[39,43],[41,42],[41,43]],[[12,3,48,3,3,12,48,3,48,12,48,40,20,20,3,3,12,20,40,3,40,20,40,3,40,40,3,12,20,40,3,20,3,40,12,3,48,12,48,3,48,48,3,12,48,12,12,12,48,3,3,48,3,3,3,3,20,3,20,20,40],[3,48,3,3,12,17,34,12,34,3,48,9,6,6,48,17,12,6,40,17,40,6,40,17,40,40,17,12,6,40,17,6,17,40,12,12,48,3,48,12,48,48,3,12,48,12,12,12,48,3,3,48,3,3,3,3,20,3,20,20,40],[12,48,3,17,17,12,34,17,34,12,34,9,6,6,48,17,12,6,40,17,40,6,40,17,40,40,17,12,6,40,17,6,17,40,12,3,48,12,48,3,48,48,17,12,34,12,12,12,48,3,3,48,3,3,3,3,20,3,20,20,40]]]]
def boundary():
    Q=tuple(tuple(sorted(set(a))) for a in zip(*AL))
    W=tuple(sorted(v for v in product(*Q) if all(sum(q>>i&1 for q in v)%2 for i in range(6))))
    U=H['OTHER']
    assert set(W)==set(AL+(U,GOAL,ALT))
    assert tuple(v for v in W if A['cap'](v))==(GOAL,)
def body(E,S,blocked):
    E=tuple(tuple(e) for e in E)
    B=A['geometry'](E,range(5))
    M=T['decompose'](B,S)
    J=H['one'](M)
    assert J['blocked']==blocked
    K=J['carrier'];assert len(K['rot'])==1
    f=K['foot'];u=K['rot'][0][2];assert K['cc'][f]==K['cc'][u]
    if not blocked:
        assert J['branches']==() and J['cycle_rank']==0
        z=J['witness']['six'];assert len(z)==6
        assert Counter(e for W in z for e in W)==dict.fromkeys(E,2)
        assert all(len(W)*2==30 and len({v for e in W for v in e})==30 for W in z)
    else:
        assert J['witness']['kind']=='pinned' and J['cycle_rank']==0
        assert J['branches']==(8,9)
        assert H['path'](K,8,9)==((8,9,33,(8,9)),)
        for p in K['pins']:
            Q=H['path'](K,f,p)
            assert Q and Q[-1][1]==p
        # A-rotation incidence at physical vertex 6 and boundary foot 5.
        assert K['rot'][0][:2]==(B['L'].index((6,7)),6)
        assert {3,12,17}==set(M['P'][B['P'][4]])
        sigma=(4,5,2,3,0,1)
        C1=tuple(sum(1<<sigma[a] for a in range(6) if z>>a&1) for z in S[2])
        hits=H['corridor_hits'](M,K,C1)
        assert set(hits)==set(K['pins']) and all(hits.values())

def main():
    boundary()
    for b,(E,S) in enumerate(DATA):body(E,S,bool(b))
    print('PASS #959: unique cap tuple, exact new A-carrier checks on prior 30/44 profiles, 44-point crossed tree with physical weight-33 connector.')
if __name__=='__main__':main()

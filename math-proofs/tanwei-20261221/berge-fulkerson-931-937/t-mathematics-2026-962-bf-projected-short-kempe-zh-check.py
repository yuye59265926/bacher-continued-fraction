"""#962: true tree-exterior conflict on prior data, ordinary gate and boundary.
No previous checks or previous number searches are run.
"""
from pathlib import Path
from runpy import run_path
from itertools import combinations
def local(f):return run_path(str(Path(__file__).with_name(f)))
T=local('t-tool-2026-bf-projected-short-kempe.py');A=T['A']
DATA=local('t-mathematics-2026-959-bf-single-rotation-carrier-zh-check.py')['DATA']

def real():
    E,S=DATA[-1];B=A['geometry'](tuple(tuple(e) for e in E),range(5));Z=S[0]
    assert T['route'](B,Z,33,2)[0]==T['route'](B,Z,34,2)[0]==1
    R=T['escape'](B,Z)
    assert R['kind']=='forbidden_35' and A['type5'](R['boundary'])==((3,5),(3,5))
    a,b=R['moves'];assert a[0]&b[0]==0 and a[1]==b[1]
    C=tuple(B['L'][i] for i in a[1])
    assert C==((0,26),(25,26),(24,25),(23,24),(7,23),(6,7),(5,6),(4,5))
    G=T['projection'](B,Z,14)
    assert set(G['ports'])=={0,1,3,4}
    assert T['openings'](G,2,4)==((0,4),(1,3))
    for q in (4,8):
        O=T['openings'](G,2,q)
        assert O==((0,4),(1,3))

def connect(C,X,P):
    R=tuple((i,Q[(k+1)%len(Q)]) for Q in C for k,i in enumerate(Q))
    E=tuple(X)+R+tuple((i,u) for i,u in P)
    D=(1,)*len(X)+tuple((2,4)[k%2] for Q in C for k in range(len(Q)))+(1,)*len(P)
    return dict(E=E,c=D,ports=tuple(u for i,u in P),lift=tuple((j,) for j in range(len(E))))

def controls():
    G=connect(((0,1,2,3),(4,5,6,7)),((2,4),(3,5)),((0,8),(1,11),(6,9),(7,10)))
    assert T['openings'](G,1,2)==((8,11),(9,10))
    W=T['contact_switch'](G,1,2,4,maxlen=4)
    assert W['changed'] and len(W['flips'])==2 and W['old']!=W['new']
    # One connected 6-cycle core with two contacts per one actual open route.
    H=connect(((0,1,2,3,4,5),),((2,5),),((0,6),(1,7),(3,8),(4,9)))
    assert T['openings'](H,1,2)==T['openings'](H,1,4)==((6,7),(8,9))
    D=T['contact_switch'](H,1,2,4)
    assert not D['changed'] and not D['short']
    assert T['contact_switch'](H,1,2,4,maxlen=4)['short']

def table():
    X={(1,3),(1,4),(2,4),(2,5),(3,5)}
    XI={tuple(sorted((t,u))) for t,u in combinations(tuple(combinations(range(1,6),2)),2) if t in X or u in X}
    XI|={(t,t) for t in X-{(3,5)}}
    for row in (2,4,5):
        for col in (2,4,5):
            for t in (2,3):
                B=tuple(z^(33 if j in (3,row) else 0)^((2|(1<<t)) if j in (1,col) else 0)
                        for j,z in enumerate(T['AB'],1))
                assert (A['type5'](B) in XI)==(row==4 or col==5)
                assert (A['cap'](B) is not None)==(row!=4 and col!=5)

def main():
    table();real();controls()
    print('PASS #962: genuine tree-exterior [35] escape, two short switches change a projected route, six-cycle repeated-contact boundary.')
if __name__=='__main__':main()

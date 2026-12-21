"""#958 author replay; 24, 30 and 44 new cubic controls, no prior real graph."""
from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path
def local(f):return run_path(str(Path(__file__).with_name(f)))
T=local('t-tool-2026-bf-matching-ternary-centres.py')
A=T['A'];C=local('t-tool-2026-cubic-small-cycle-cuts.py')
e=A['edge']
AL=((12,3,48,3,3),(3,48,3,3,12),(12,48,3,17,17))
GOAL=(12,48,3,3,3)
K12=(12,)*3;K48=(48,)*3;K3=(3,)*3;K40=(40,)*3;K20=(20,)*3
V=(12,3,12);Vo=(3,12,3);U=(48,48,34);Uo=(3,3,17)
R=(3,12,17);R0=(40,9,9);W=(12,17,12)
I=(48,34,34);Io=(3,17,17);I2=(20,6,6)
P=(3,48,48);Po=(48,3,3)

FIX={
 0:{
 K12:((10,15),(17,21),(18,22),(14,23),(13,16),(11,20),(12,19)),
 K48:((16,18),(9,20),(7,23),(6,22),(8,17),(19,21)),
 K3:((19,23),(18,20),(17,22),(16,21))},
 1:{
 K12:((9,19),(10,22),(20,29),(25,28),(8,24),(18,23),(16,27),(11,17),(21,26)),
 K48:((15,24),(22,23),(12,28),(13,26),(25,27),(14,29)),
 K3:((25,26),(24,28),(23,29),(22,27))},
 2:{
 K12:((27,33),(22,36),(30,34),(10,32),(16,37),(29,31),(28,35)),
 K48:((32,33),(24,31),(25,37),(23,34),(26,35),(30,36)),
 K3:((32,40),(38,42),(33,41),(30,39),(35,36),(34,37),(31,43)),
 K40:((41,43),(11,19),(20,39),(12,38),(15,42),(13,21),(17,40),(14,18)),
 K20:((41,42),(39,43),(38,40))}}

def bird(k):
    h=tuple(range(5));w=5;n=6;F={e(4,w):R}
    arms={q:[] for q in FIX[k]}
    def new():
        nonlocal n
        u=n;n+=1
        return u
    def add(v,w,z):
        p=e(v,w);assert p not in F and v!=w;F[p]=z
    def wire(u,v,n0,X,Y,K):
        S=(u,)+tuple(new() for _ in range(n0))+(v,)
        for i,(x,y) in enumerate(zip(S,S[1:])):add(x,y,(X,Y)[i%2])
        arms[K].extend(S[1:-1])
    v=w
    if k:
        u,v=new(),new()
        add(u,v,R);add(w,u,W)
        if k==1:wire(w,u,4,I,Io,K12)
        else:
            x,y=new(),new()
            add(x,y,R0);add(x,1,P)
            for a,b in ((w,x),(u,y)):
                j=new();add(a,j,I);arms[K12].append(j)
                wire(j,b,5,Io,I2,K40)
            wire(y,2,1,P,Po,K12)
    wire(v,0,4,V,Vo,K48)
    wire(v,3,3,U,Uo,K12)
    if k<2:wire(1,2,3,P,Po,K12)
    neutral=tuple(new() for _ in range(8))
    for c in (K12,K48,K3):arms[c].extend(neutral)
    if k==2:
        more=tuple(new() for _ in range(6))
        for c in (K40,K3,K20):arms[c].extend(more)
    for c,Q in FIX[k].items():
        assert Counter(x for z in Q for x in z)==Counter(arms[c])
        for u,v in Q:add(u,v,c)
    E=tuple(sorted(tuple(F)+tuple(e(i,(i+1)%5) for i in range(5))))
    assert n==(24,30,44)[k]
    assert not tuple(C['cyclic_cubic_cuts'](n,E,hi=4))
    assert not tuple(C['cyclic_cubic_cuts'](n,E,nonpentagonal=True))
    assert tuple(C['cyclic_cubic_cuts'](n,E,lo=5))
    B=A['geometry'](E,h);S=tuple(tuple(F[e][j] for e in B['L']) for j in range(3))
    assert tuple(tuple(Z[i] for i in B['P']) for Z in S)==AL
    assert tuple(A['type5'](a) for a in AL)==(((1,3),(1,3)),((2,5),(2,5)),((1,2),(1,3)))
    M=T['decompose'](B,S)
    assert M['kind']=='matching'
    assert tuple(B['L'][i] for i in M['high'])==(((4,5),) if k==0 else ((4,5),(6,7)))
    assert M['charge']==(0 if k==0 else 18)
    b=B['P'][4]
    assert M['ends'][b][0][0]==(0 if not k else 2)
    if k:
        a,=M['rot']
        assert B['L'][a]==(6,7) and {c for c,W in M['ends'][a]}=={0,2}
        assert T['median'](M) is None
    else:
        Z=T['median'](M)
        assert tuple(Z[i] for i in B['P'])==GOAL
    Z=T['solve'](M,GOAL)
    Q=A['solve'](A['prep'](B,S),GOAL)
    assert (Z is None)==(Q is None)==(k==2)
    if Z is not None:
        G=A['matchings'](B,Z,A['cap'](GOAL));assert len(G)==6
        assert Counter(e for Y in G for e in Y)==dict.fromkeys(E,2)
        assert all(len(Q)*2==n and {v for e in Q for v in e}==set(range(n)) for Q in G)
    caps=tuple(v for v in product(*(M['D'][i] for i in B['P'])) if A['cap'](v))
    assert caps==(GOAL,)
    if k==2:
        # This is a box countercontrol, not a BF counterexample.
        colours=(1,2,4,2,4,1,4,4,2,1,2,4,1,4,2,4,1,2,4,2,1,2,2,4,1,4,4,2,1,2,4,2,1,
                 4,1,1,2,1,4,1,4,1,1,2,2,4,1,1,2,4,2,1,4,2,1,4,1,4,4,2,4,2,1,2,2,1)
        assert len(colours)==len(E)
        assert all({c for a,c in zip(E,colours) if u in a}=={1,2,4} for u in range(n))
        q=B['L'].index((5,10));a,c=(B['P'][i] for i in (1,2))
        assert all(M['minority'][j]==0 for j in (q,a,c))
        assert M['bit'][q]==M['bit'][a]==M['bit'][c]
        # Port 5 target 3 forces this binary variable on; 2 and 3 force it off.
        assert M['ends'][b][0][1][0]==M['bit'][q]
        assert M['low'][a]==GOAL[1] and M['low'][c]==GOAL[2]

def main():
    for k in range(3):bird(k)
    print('PASS #958: true [12] caps in matched-centre and repairable rotation controls; same named boundary, one rotation, target impossible in 44-point local box.')
if __name__=='__main__':main()

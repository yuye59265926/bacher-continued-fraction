"""#945 author cold replay. Python 3 (no -O). Only A468+A457 alongside.
Independent 14-orbit real-row certificates precede the whole-menu comparison.
"""
from pathlib import Path
from runpy import run_path
from itertools import permutations
from collections import Counter
def local(f):return run_path(str(Path(__file__).with_name(f)))
A=local("t-tool-2026-bf-petersen-sixpole-replace.py")
C=local("t-tool-2026-cubic-small-cycle-cuts.py")
K=((0,1),(2,3),(0,2),(1,3),(0,3),(1,2))
DATA=(
( (3,3,12,12,48,48),'010101',1),
((3,3,12,20,40,48),'010101',6),
((3,3,20,20,40,40),'001111',6),
((3,3,20,24,36,40),'001111',3),
((3,5,6,24,40,48),'001110',6),
((3,5,10,20,40,48),'001110',12),
((3,5,12,18,40,48),'010110',8),
((3,5,18,20,40,40),'010111',24),
((3,5,18,24,36,40),'011011',24),
((5,5,18,18,40,40),'110011',8),
((5,5,18,24,34,40),'011011',12),
((5,6,17,24,34,40),'010110',12),
((5,10,17,20,34,40),'010110',4),
((5,10,17,24,34,36),'110001',4),
)

def literal(n,E,L):
    R=[]
    for j in range(6):
        X=tuple(e for e in range(len(E)) if L[j]>>e&1)
        assert sorted(v for e in X for v in E[e] if v<n)==list(range(n))
        R.append(sum(1<<(v-n) for e in X for v in E[e] if v>=n))
    assert all(sum(m>>e&1 for m in L)==2 for e in range(len(E)))
    return tuple(sorted(R))

def starlift(E,Qn,feet,parts,centre):
    Q=E[:12]
    if centre:
        X=A["stubs"](4,((0,1),(0,2),(0,3)),tuple(1+i//2 for i in range(6)));xn=4
    else:
        P=parts[0]
        X=A["stubs"](2,(),tuple(int(j not in P) for j in range(6)));xn=2
    U=A["real_menu"](Qn,E);V=A["real_menu"](xn,X)
    assert V.keys()<=U.keys()
    p=min(V)
    def ordered(R,E,n):
        def key(r):return sum(1<<(u-n) for e,a in enumerate(E) if r>>e&1 for u in a if u>=n)
        return tuple(sorted(R,key=key))
    LL=ordered(U[p],E,Qn);RR=ordered(V[p],X,xn);k=len(X)-6
    assert all((l>>12)==(r>>k) for l,r in zip(LL,RR))
    H=list(Q)+[(Qn+u,Qn+v) for u,v in X[:k]]+[(u,Qn+v) for u,(v,_) in zip(feet,X[k:])]
    Z=tuple((l&4095)|((r&((1<<k)-1))<<12)|((l>>12)<<(12+k)) for l,r in zip(LL,RR))
    assert literal(Qn+xn,H,Z)==(0,)*6
    assert all(len(A["connected"](Qn+xn,H,j))==Qn+xn for j in range(len(H)))
    return H

def heptacore(a,b,c,Z):
    L=(a,a-1,b,b-1,c-1,c);H=[];P=[];n=4
    for k,((u,v),l) in enumerate(zip(K,L)):
        for _ in range(l-1):
            H.append((u,n));P.append((n,k//2));u=n;n+=1
        H.append((u,v))
    E=H+[(v,n+j) for j,(v,_) in enumerate(P)]
    assert n==11 and len(P)==7 and len(E)==len(Z)
    assert tuple(k for v,k in P)==Z[len(H):]
    assert all({Z[j] for j,e in enumerate(E) if i in e}=={0,1,2} for i in range(n))

def main():
    n,E=A["petersen"]();F=A["real_menu"](n,E)
    raw=A["prescribed"]()
    sym=tuple(tuple(K.index(tuple(sorted((pi[u],pi[v])))) for u,v in K)
              for pi in permutations(range(4)))
    R={}
    for r,p in A["matchings"](n,E):R.setdefault(p,[]).append(r)
    for H in R.values():H.sort()
    assert len(R)==15 and all(len(H)==2 for H in R.values())
    U=set()
    for p,b,k in DATA:
        assert literal(n,E,tuple(R[m][int(x)] for m,x in zip(p,b,strict=True)))==p
        J={A["relabel"](p,pi) for pi in sym}
        assert len(J)==k and not U&J;U|=J
    assert U==raw==F.keys() and len(U)==130
    assert all(literal(n,E,H)==p for p,H in F.items())
    expect=((42,0),(40,720),(92,0),(73,0),(147,0),(143,0),(135,0),(130,0),(120,0))
    for (name,m,G),want in zip(A["connected_catalogue"](),expect,strict=True):
        M=A["real_menu"](m,G)
        assert (len(M),sum(all(A["relabel"](p,pi) in F for p in M)
                           for pi in permutations(range(6))))==want
    wire=((0,1),(2,3),(4,5))
    assert (0,0,0,0,63,63) in A["real_menu"](0,wire) and (0,0,0,0,63,63) not in F
    T=A["real_menu"](2,((0,2),(0,3),(0,4),(1,5),(1,6),(1,7)))
    assert len(T)==21 and T.keys()<=F.keys()
    H=E[:12];feet=tuple(a for a,b in E[12:]);J=A["tripod_split"](10,H,feet)
    H12=starlift(E,10,feet,J["parts"],False);assert tuple(H12)==J["graph"]
    H14=starlift(E,10,feet,(),True)
    assert not tuple(C["cyclic_cubic_cuts"](14,H14,lo=1,hi=5))
    path=((0,1),(1,2),(2,3));p=(0,0,1,2,3,3)
    X=A["tripod_split"](4,path,p)
    assert X["forbidden"]==(7,) and len(set(X["graph"]))==9
    assert all(len(A["connected"](6,X["graph"],j))==6 for j in range(9))
    heptacore(2,2,4,(1,2,2,2,0,1,0,1,0,0,1,0,1,0,1,2,2,2,2,2))
    heptacore(2,3,3,(1,2,0,2,0,2,0,2,0,1,1,0,1,0,1,1,1,2,2,2))
    print("PASS #945: all 130 profiles; 14 physical lifts; 6/8-vertex deletion; bridge and exact-menu controls; two heptacore repairs")
if __name__=="__main__":main()

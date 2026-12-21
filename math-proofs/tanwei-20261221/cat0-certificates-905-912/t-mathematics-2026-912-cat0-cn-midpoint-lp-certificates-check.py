"""Cold replay for #912. A435 and this script, Python stdlib only."""
from fractions import Fraction as F
from itertools import combinations, permutations
from pathlib import Path
from runpy import run_path
import random

TOOL="t-tool-2026-cat0-cn-midpoint-lp-certificates.py"


def exact_triangle(D):
    for a,b,c in permutations(range(len(D)),3):
        u,v,w=F(D[a][b]),F(D[a][c]),F(D[c][b])
        e=u-v-w
        if e>0 and e*e>=4*v*w:
            return False
    return True


def fill_tree(T, pts):
    """Positive control in a genuine multi-arm tree; not generally Hilbert."""
    p=list(pts)
    def d(a,b):
        i,x=a; j,y=b
        return abs(x-y) if i==j else x+y
    for a,b in T.parents:
        i,x=p[a];j,y=p[b]
        if i==j:
            p.append((i,(x+y)/2))
        elif x>=y:
            p.append((i,(x-y)/2))
        else:
            p.append((j,(y-x)/2))
    return [[d(a,b)**2 for b in p] for a in p]


def plain_quad(a,b,c,d,t,s):
    R={}
    def put(i,j,v):
        ij=tuple(sorted((i,j)))
        if i!=j:
            R[ij]=R.get(ij,0)+v
    for i,w in ((a,1-t),(b,t)):
        for j,v in ((c,1-s),(d,s)):
            put(i,j,w*v)
    put(a,b,-t*(1-t))
    put(c,d,-s*(1-s))
    return {q:v for q,v in R.items() if v}


def main():
    A=run_path(str(Path(__file__).with_name(TOOL)))
    T,level,primal=A["Terms"],A["level"],A["check_primal"]
    quad,cut,ev=A["dyadic_quad"],A["combine_cut"],A["evaluate"]
    dist,box=A["distortion_floor"],A["box_upper"]
    f=lambda a,b: (a-b)**2
    rng=random.Random(912435)

    # An honest metric, but the level-one auxiliary distances need not be metrics.
    D=[[0,4,10,2],[4,0,10,2],[10,10,0,20],[2,2,20,0]]
    assert exact_triangle(D)
    L=level(4,1)
    assert L.parents==list(combinations(range(4),2))
    assert len(level(4,2))==49
    W=[[1,F(5,2),F(1,2),F(5,2),F(3,2),1],
       [1,F(5,2),F(3,2),F(5,2),F(1,2),1],
       [9,F(5,2),F(19,2),F(5,2),F(19,2),5],
       [1,F(15,2),F(1,2),F(15,2),F(1,2),5]]
    M=[D[i]+W[i] for i in range(4)]+[[W[i][j] for i in range(4)]+[0]*6
                                      for j in range(6)]
    assert primal(L,M,D)["status"]=="feasible_relaxation"
    assert not exact_triangle(M)
    A1=T(4); P1=quad(A1,2,3,0,1,F(1,2),F(1,2))
    assert ev(cut(A1,P1),D)==0
    A2=T(4); P2=quad(A2,2,3,0,1,F(3,4),F(1,2))
    C=cut(A2,P2)
    assert len(A2)==7 and len(P2)==6
    assert ev(C,D)==-F(3,4)
    assert dist(C,D)==F(19,16)
    assert box(C,D,[[F(9,8)*z for z in r] for r in D])==-F(1,4)
    assert box(C,D,[[F(19,16)*z for z in r] for r in D])==0
    # A point just below the exact optimal squared distortion is ruled out
    # by a later sparse dyadic cut (no full level generation).
    grow = []
    for k in range(2,12):
        best=(F(0),None)
        for j in range((1<<k)//2,(1<<k)*7//8+1):
            a=T(4); p=quad(a,2,3,0,1,F(j,1<<k),F(1,2))
            assert len(a.parents)<=k+1
            r=dist(cut(a,p),D)
            if r>best[0]:
                best=(r,F(j,1<<k))
        grow.append(best)
    assert grow[0][0]==F(19,16) and grow[-1][0]>F(297,250)
    assert all(grow[i][0]<=grow[i+1][0] for i in range(len(grow)-1))
    assert 2*grow[-1][0]**2-15*grow[-1][0]+15>0
    assert 2*F(11883,10000)**2-15*F(11883,10000)+15<0

    # Cross-check one thousand cuts including repeated labelled vertices,
    # dyadic endpoints, highly unbalanced parameters, and long paths.
    for k in range(1000):
        n=4
        i,j,a,b=(rng.randrange(n) for _ in range(4))
        p=rng.randrange(0,12); q=rng.randrange(0,12)
        t=F(rng.randrange((1<<p)+1),1<<p)
        s=F(rng.randrange((1<<q)+1),1<<q)
        X=T(n)
        proof=quad(X,i,j,a,b,t,s)
        assert cut(X,proof)==plain_quad(i,j,a,b,t,s)
        assert len(X.parents)<=p+q
    # True distance tables and all their formal term witnesses.
    for t in range(18):
        X=level(4,2)
        Z=fill_tree(X,[(i,F(rng.randrange(1,9),rng.randrange(1,4))) for i in range(4)])
        assert primal(X,Z)["status"]=="feasible_relaxation"
    for t in range(12):
        X=level(4,2)
        pts=[(F(rng.randrange(-7,8),3), F(rng.randrange(-7,8),5)) for _ in range(4)]
        for i,j in X.parents:
            pts.append(tuple((a+b)/2 for a,b in zip(pts[i],pts[j])))
        Z=[[sum(f(a,b) for a,b in zip(x,y)) for y in pts] for x in pts]
        assert primal(X,Z)["status"]=="feasible_relaxation"

    # Fail closed: negative multiplier, uncancelled midpoint, foreign input.
    for bad in (((-1,("nonneg",0,1)),),((1,("cn",4,2)),)):
        try: cut(A2,bad)
        except ValueError: pass
        else: raise AssertionError("must reject bad proof")
    B=[r[:] for r in D]
    B[0][1]=B[1][0]=5
    assert primal(L,M,B)["status"]=="invalid"
    print("PASS: exact mean rows on 30 CAT(0) arrays, 1000 symbolic compiler identities,")
    print("a strict 4-point first-level false positive, its six-atom deeper cut, and dyadic distortion floor",grow[-1])


if __name__=="__main__":
    main()

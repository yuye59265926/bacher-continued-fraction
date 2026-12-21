"""Replay #805 with A328 in the same directory; Python standard library."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import comb, prod
from pathlib import Path
from random import Random
from runpy import run_path

M=run_path(str(Path(__file__).with_name("t-tool-2026-angle-bernstein-certificate.py")))
bern, family, probe=(M[n] for n in ("bernstein","slope_family","boundary_probe"))
build, balance, fan=(M[n] for n in ("build_cover","balance_quadtree","conforming_triangles"))
area=M["twice_area"]
rnd=Random(805)

SLOTH = {(4,0):21,(3,1):24,(3,0):-36,(2,2):18,(2,1):-24,
         (2,0):18,(1,3):12,(1,2):-12,(0,4):30}
PERT={(2,0):F(3,2),(1,3):F(-3,2),(0,6):2,(2,1):-F(1,4),
      (1,4):-F(1,8),(0,7):F(1,5)}
# PERT globally positive off 0: |x*y^3| <= (x^2+y^6)/2 and 0<=y<=1.
# After the listed negative terms the coefficients of x^2,y^6 are still > 0.

def blossom(p,T,a):
    # Independent coefficient by sampling disjoint groups of ordered slots.
    D=sum(a)
    v=sum(([w]*k for w,k in zip(T,a)),[])
    out=F(0)
    for (i,j),c in p.items():
        s=F(0)
        for I in combinations(range(D),i):
            for J in combinations([l for l in range(D) if l not in I],j):
                s+=prod(v[l][0] for l in I)*prod(v[l][1] for l in J)
        out+=F(c)*s/(comb(D,i)*comb(D-i,j))
    return out

def shifted(p,e):
    return p|{(0,0):p.get((0,0),0)+e}

def check_mesh(p,e,cover,well_shaped,simplex=False):
    stream=fan(cover)
    triangles=list(M["clip_unit_simplex"](stream) if simplex else stream)
    assert sum(map(area,triangles))==(1 if simplex else 2)
    E=Counter()
    for T in triangles:
        assert area(T)>0
        assert min(bern(shifted(p,e),T,cover.degree).values())>=0
        if well_shaped:
            lens=sorted(sum((u-v)**2 for u,v in zip(T[i],T[j])) for i,j in combinations(range(3),2))
            assert lens[0]==lens[1] and lens[2]==2*lens[0]
        for i,j in ((0,1),(1,2),(2,0)):
            E[tuple(sorted((T[i],T[j])))]+=1
    for edge,n in E.items():
        u,v=edge
        boundary=any(u[i]==v[i] and u[i] in (0,1) for i in (0,1))
        if simplex and sum(u)==sum(v)==1:
            boundary=True
        assert n==(1 if boundary else 2)
    return len(triangles)

def check():
    n=0
    for p in (family(2),family(3),PERT,SLOTH):
        d=max(sum(ij) for ij in p)
        for D in (d,d+2):
            for _ in range(5):
                T=((F(0),F(rnd.randrange(4),8)),(F(0),F(rnd.randrange(4,8),8)),
                   (F(rnd.randrange(1,8),8),F(rnd.randrange(8),8)))
                bs=bern(p,T,D)
                for a in rnd.sample(list(bs),min(9,len(bs))):
                    assert bs[a]==blossom(p,T,a)
                    n+=1
    w=0
    for p,r,B in ((family(2),2,-2),(family(3),3,-2),(SLOTH,2,-12),(PERT,3,-F(3,2))):
        d=max(sum(ij) for ij in p)
        for D in (d,d+2,d+5):
            for kap in (F(1),F(3,8),F(1,20)):
                for Y in (F(0),F(1,5),F(1)):
                    T,a,c=probe(p,D,r,0,F(7,8),(F(3,4),Y),kap)
                    assert c==B*T[2][0]*T[1][1]**r/(D*comb(D-1,r)) < 0
                    w+=1
    # Sloth Gram leading principal minors via exact elimination.
    A=[[F(x) for x in row] for row in ((18,-18,-12,-6),(-18,21,12,0),
                                      (-12,12,18,6),(-6,0,6,30))]
    determinant=F(1)
    minors=[]
    for k in range(4):
        v=A[k][k]
        determinant*=v
        minors.append(determinant)
        for i in range(k+1,4):
            z=A[i][k]/v
            for j in range(k+1,4):
                A[i][j]-=z*A[k][j]
    assert minors==[18,54,540,8424]
    mesh=0
    for p,r,h in ((family(2),2,10),(family(2),2,18),(family(3),3,14),
                  (SLOTH,2,16),(PERT,3,14)):
        e=F(1,2**h)
        for g in (1,r):
            c=build(p,e,grade=g)
            cum=balance(c) if g==1 else c
            if g==1:
                assert len(cum.internal)<=9*len(c.internal)
            mesh+=check_mesh(p,e,cum,g==1)
    for g in (1,2):
        c=build(SLOTH,F(1,2**16),grade=g)
        mesh+=check_mesh(SLOTH,F(1,2**16),balance(c) if g==1 else c,g==1,True)
    positive={(2,0):1,(1,3):2,(0,6):2}
    assert not build(positive,F(0),degree=8).internal
    try:
        build(family(2),0,max_depth=5)
    except RuntimeError:
        pass
    else:
        raise AssertionError("zero-epsilon counterexample was accepted")
    rows=[]
    for h in (12,20,28,36,44):
        e=F(1,2**h)
        iso=build(family(2),e,grade=1)
        gra=build(family(2),e,grade=2)
        rows.append((h,len(iso.leaves),len(gra.leaves)))
    print("PASS #805/A328:",n,"blossoms;",w,"origin probes;",mesh,
          "rechecked conforming triangles; positive/depth-cap controls")
    print("r=2, (log2(1/epsilon), isotropic raw cells, graded raw cells):", rows)

if __name__=="__main__":
    check()

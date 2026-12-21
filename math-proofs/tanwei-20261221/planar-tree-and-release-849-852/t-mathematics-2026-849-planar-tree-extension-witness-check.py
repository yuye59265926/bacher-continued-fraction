"""Cold replay for #849/A372. Same-directory A372 only."""
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path
from random import Random
A=run_path(str(Path(__file__).with_name("t-tool-2026-planar-tree-extension-witness.py")))
tree,wn,gram=(A[k] for k in ("caterpillar","witnesses","boundary_gram"))
rng=Random(849372)
C=0
for n in (1,2,3,4,7,15,28,45):
    P,E,B=tree(n)
    nn=len(P)
    assert len(E)==nn-1 and len(B)==n+2 and len(set(P))==nn
    D=[[] for _ in P]
    for i,j in E:
        D[i].append(j);D[j].append(i)
        x,y=(P[i][h]-P[j][h] for h in range(2))
        assert 3*x*x/4+y*y==1
    for i in range(n):
        assert len(D[i])==3
        assert all(sum(P[j][h] for j in D[i])==3*P[i][h] for h in range(2))
        V=[(P[j][0]-P[i][0],P[j][1]-P[i][1]) for j in D[i]]
        assert all(a[0]*b[1]-a[1]*b[0]!=0 for j,a in enumerate(V) for b in V[j+1:])
    assert all(len(D[j])==1 for j in B)
    # Independent full-boundary energy identity for arbitrary exact perturbation.
    Q,E,B,_,s=wn(n)
    V=[tuple(x+F(rng.randrange(-3,4),11) for x in q) if i<n else q for i,q in enumerate(Q)]
    energy=lambda P:sum(3*(P[i][0]-P[j][0])**2/4+(P[i][1]-P[j][1])**2 for i,j in E)
    U=[tuple(x-y for x,y in zip(v,q)) for v,q in zip(V,Q)]
    assert energy(Q)==len(E)*s*s and energy(V)==energy(Q)+energy(U)
    M=10*(n+1);h=F(1,M*M)
    for lifted in (False,True):
        for b in B:
            Q,E,B,V,s=wn(n,b,lifted)
            assert all(Q[j]==V[j] for j in B if j!=b)
            for i,j in E:
                u=tuple(a-b for a,b in zip(V[i],V[j]))
                assert 3*u[0]**2/4+sum(x*x for x in u[1:])<=1-F(7,16)*h
            C+=1
    if n<=15:
        G0,G1=gram(n,False),gram(n,True)
        assert all(G1[i][j]-G0[i][j]==F(i==j,16*M*M)
                   for i in range(len(G0)) for j in range(len(G0)))
print("PASS:",C,"exact deletion witnesses (planar + SPD lift);",
      "8 full-boundary energy and non-collinear stress cases")

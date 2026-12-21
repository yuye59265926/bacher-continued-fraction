#!/usr/bin/env python3
"""Author cold replay for #823/A346; standard library."""
from fractions import Fraction as F
from itertools import product
from cmath import exp
from math import pi,cos
from pathlib import Path
from random import Random
from runpy import run_path
T=run_path(str(Path(__file__).with_name("t-tool-2026-two-zero-cycles.py")))
best,cycle,bn,K,rho,tab=[T[k] for k in
    ("best_cycles","cycle_partition","bottleneck","kernel_box","rho_box","table_box")]
rng=Random(823346)


def parts(n,v=2):
    if n==0:
        yield ()
    for x in range(v,n+1):
        for p in parts(n-x,x):
            yield (x,)+p


np=0
for m in range(3,37):
    g=best(m)
    r=bn(g)
    for p in parts(m):
        z=bn(p)
        if z!=r:
            assert K(z,0,35)[1]<K(r,0,35)[0],(m,p,g)
        np+=1

nk=0
for l in range(2,31):
    D=[K(l,j,38) for j in range(l)]
    assert D[0]==D[1]
    assert sum(a for a,b in D)<=1<=sum(b for a,b in D)
    for j in range(2,l):
        assert D[j][1]<D[0][0]
    vals=[float((a+b)/2) for a,b in D]
    vs=[abs(sum(vals[j]*exp(2j*pi*k*j/l) for j in range(l))) for k in range(l)]
    assert max(vs)<1.0000000001
    assert abs(vs[0]-1)<1e-10
    L=sum(abs(cos(pi*j/l)) for j in range(l))/l
    assert abs(L-vals[0])<1e-10
    nk+=1

nt=0
for L in [(2,2),(2,3),(3,),(3,3),(3,5,5),(7,),(4,),(6,),(5,),(3,3,4),(2,6,9),(5,7,11)]:
    m=sum(L)
    D=tab(L,36)
    R=rho(L,35)
    start=0
    Z=set()
    for l in L:
        for i in range(l):
            Z.add((start+i,start+i))
            Z.add((start+i,start+(i+1)%l))
        start+=l
    for i,j in product(range(m),repeat=2):
        a,b=D[i][j]
        assert (a,b)==(0,0) if (i,j) in Z else a>0
    for row in (*D,*zip(*D)):
        assert sum(a for a,b in row)<=1<=sum(b for a,b in row)
    V=[list(row) for row in D]
    start=0
    sigma=0
    for l in L:
        p=[float(sum(V[start][start+j])/2) for j in range(l)]
        for k in range(1,l):
            sigma=max(sigma,abs(sum(p[j]*exp(2j*pi*k*j/l) for j in range(l))))
        start+=l
    if len(L)>1:
        z=float(sum(R)/2)
        x=0
        for i,l in enumerate(L):
            u=0
            for j,v in enumerate(L):
                if i==j:
                    mu=-z*(1-l/m)
                    # Diagonal cell is a zero of the mask; sum over the block instead.
                    y=sum(float(sum(D[x][u+k])/2) for k in range(l))-l/m
                    assert abs(y-mu)<1e-9
                else:
                    y=float(sum(D[x][u])/2)-1/m
                    assert abs(y-z/m)<1e-9
                u+=v
            x+=l
        sigma=max(sigma,z)
    assert float(R[0])-1e-9<=sigma<=float(R[1])+1e-9
    I=list(range(m));J=list(range(m))
    rng.shuffle(I);rng.shuffle(J)
    mask={(I[i],J[j]) for i,j in Z}
    parts0=cycle(m,mask)
    assert sorted(map(lambda p:len(p[0]),parts0))==sorted(L)
    assert {(A[i],B[(i+t)%len(A)]) for A,B in parts0 for i in range(len(A)) for t in (0,1)}==mask
    h, Mb=T["complete_box"](m,mask,30)
    assert {(i,j) for i,j in product(range(m),repeat=2) if Mb[i][j]==(0,0)}==mask
    assert max(h[0],R[0])<=min(h[1],R[1])
    nt+=1

# Varied-degree polar-block condition: sizes 3 and 4, each block off-diagonal
# forbidden. Full Q_i = -I+2J/l, tau_i=2/l; the criterion gives 14/5 for C.
m=7
Tmax=F(14,5)
D=[[Tmax/m]*m for _ in range(m)]
p=0
for l in (3,4):
    mu=-Tmax*(F(1,l)-F(1,m))
    amp=(1+mu)*l
    assert 0<=amp<=Tmax
    for i,j in product(range(p,p+l),repeat=2):
        D[i][j]=mu-amp*(F(1,l)-(i==j))
        assert (D[i][j]==-1) if i!=j else (D[i][j]>-1)
    p+=l
assert all(sum(row)==0 for row in D) and all(sum(col)==0 for col in zip(*D))
assert rho((3,3,3))[0]<=F(1,5)<=rho((3,3,3))[1]
assert rho((3,5))[0]>rho((3,3,3))[1]
print(f"PASS {np} cycle partitions, {nk} polar kernels, {nt} certified tables with shuffled masks, "
      "mixed-degree and exact rational controls")

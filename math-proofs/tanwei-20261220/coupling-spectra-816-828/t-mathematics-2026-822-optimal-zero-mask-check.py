#!/usr/bin/env python3
"""Author cold replay for #822/A345; Python standard library."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from random import Random
from runpy import run_path

here=Path(__file__).parent
T=run_path(str(here/"t-tool-2026-optimal-zero-mask.py"))
A=T["A"]
classify,complete,penalty=[T[k] for k in ("classify","optimal_for_mask","mixed_squared_penalty")]
xval,psd=A["high_x"],A["spectral_check"]
rng=Random(822345)


def mask(m,s,t,permute=False):
    Z=set()
    u=v=s
    for i in range(s):
        if i<t:
            Z.update(((i,i),(u,i),(i,v)))
            u+=1
            v+=1
        else:
            Z.update(((i,v),(i,v+1),(u,i),(u+1,i)))
            u+=2
            v+=2
    for i,j in zip(range(u,m),range(v,m),strict=True):
        Z.add((i,j))
    if permute:
        I=list(range(m));J=list(range(m))
        rng.shuffle(I);rng.shuffle(J)
        Z={(I[i],J[j]) for i,j in Z}
    return Z


yes=no=0
for s in range(1,10):
    for r in range(5):
        m=3*s+r
        if m<16:
            continue
        for t in sorted({0,1,s-1,s}):
            Z=mask(m,s,t,True)
            status,_=classify(m,Z)
            e="paired" if t==s else "mixed" if t else "single_residual" if r==1 else "separate"
            assert status==e
            out=complete(m,Z)
            if e in ("paired","separate"):
                rho,M=out
                R={(i,j) for i,j in product(range(m),repeat=2) if M[i][j]==0}
                assert R==Z and all(sum(row)==1 for row in M)
                assert all(sum(col)==1 for col in zip(*M))
                if (yes%3)==0:
                    assert psd(M,rho)
                    assert not psd(M,rho-F(1,m**5))
                yes+=1
            else:
                assert out is None
                no+=1

# A code path with a prescribed mask containing more than two zeros in a row.
Z=mask(18,5,5)
Z.remove((6,1))
Z.add((0,4))
assert classify(18,Z)[0]=="degree"

# Into the overlap case without changing row or column degrees.
Z=mask(18,5,5)
Z.remove((0,5))
Z.remove((6,1))
Z.add((0,1))
Z.add((6,5))
assert classify(18,Z)[0]=="overlap"


def feasible(m,Z):
    """Sum one allowed perfect matching through each allowed cell."""
    W=[[0]*m for _ in range(m)]
    C=0

    def build(x,y):
        J={y:x}
        def aug(i,seen):
            for j in range(m):
                if j==y or j in seen or (i,j) in Z:
                    continue
                seen.add(j)
                if j not in J or aug(J[j],seen):
                    J[j]=i
                    return True
            return False
        for i in range(m):
            if i!=x:
                assert aug(i,set())
        return J

    for i,j in product(range(m),repeat=2):
        if (i,j) not in Z:
            for y,x in build(i,j).items():
                W[x][y]+=1
            C+=1
    return tuple(tuple(F(x,C) for x in row) for row in W)


gap=0
for m,s in ((16,2),(16,4),(18,5),(21,7),(25,8),(31,3)):
    Z=mask(m,s,s-1,True)
    M=feasible(m,Z)
    p=penalty(m,s)
    rho=2*xval(m,s)*xval(m,s)
    assert p>0
    assert not psd(M,rho+p)
    gap+=1

# Two non-symmetric completions with exactly the same optimum and zero mask.
for m,s,t,I,J in [(18,6,0,(6,7),(8,9)),(16,5,5,(10,11),(12,13))]:
    Z=mask(m,s,t,False)
    rho,M=complete(m,Z)
    W=[list(row) for row in M]
    for i,x in enumerate(I):
        for j,y in enumerate(J):
            W[x][y]+=F((-1)**(i+j),100*m)
    assert not all(W[i][j]==W[j][i] for i,j in product(range(m),repeat=2))
    assert {(i,j) for i,j in product(range(m),repeat=2) if W[i][j]==0}==Z
    assert psd(W,rho)

hcalc=0
for m in range(16,181):
    for s in range(1,m//3+1):
        x=xval(m,s)
        y=(1-2*(s-1)*x)/(m-2*s)
        H=2*s*(1-(s-1)*x)/(m-s)
        h=1-H-s*y
        r=m-3*s
        if r==1:
            assert h<0
        if r>=2:
            w=h/(r-1)
            assert w>0 and w*w<2*x*x
        hcalc+=1
print(f"PASS {yes} exact feasible masks, {no} rejected boundary/mixed masks, "
      f"{gap} quantitative mixed controls, {hcalc} residual bounds, degree, overlap and 2 nonunique controls")

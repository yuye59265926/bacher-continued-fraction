#!/usr/bin/env python3
"""Author exact brackets and deterministic finite diagnostics for #819."""
from fractions import Fraction as Q
from math import pi
from pathlib import Path
from random import Random
from runpy import run_path

T=run_path(str(Path(__file__).with_name("t-tool-2026-one-extra-uniform-coupling.py")))
table,extract,inertia,bracket=[T[k] for k in
 ("table","extract_three","forest_inertia","gap_bracket")]
rng=Random(819342)


def gap_cmp(P,t):
    m=len(P)
    A=[[(1-t)*(i==j)-m*m*sum(x*y for x,y in zip(P[i],P[j]))
        for j in range(m)] for i in range(m)]
    S=[[A[i][j]-A[i][-1]-A[-1][j]+A[-1][-1]
        for j in range(m-1)] for i in range(m-1)]
    zero=False
    for i in range(m-1):
        z=S[i][i]
        if z<0:
            return -1
        if not z:
            if any(S[i][j] for j in range(i+1,m-1)):
                return -1
            zero=True
        else:
            for j in range(i+1,m-1):
                for k in range(j,m-1):
                    S[k][j]=S[j][k]=S[j][k]-S[i][j]*S[i][k]/z
    return 0 if zero else 1


ncert=nrecover=0
for _ in range(130):
    d=rng.randint(3,6)
    S=[rng.randint(1,4) for i in range(d)]
    if _%3==0:
        S[rng.randrange(d)]=0
    L=tuple(2*s+1 for s in S)
    w=[rng.randrange(1,21) for i in S]
    A=tuple(Q(x,sum(w)) for x in w)
    P=table(L,A)
    m=len(P)
    assert all(sum(row)==Q(1,m) for row in P)
    assert all(sum(col)==Q(1,m) for col in zip(*P))
    assert sum(x>0 for row in P for x in row)==2*m+d-2
    l,u=bracket(L,A,20)
    assert gap_cmp(P,l)>=0 and gap_cmp(P,u)<=0
    ncert+=1
    if d==3:
        i=list(range(m));rng.shuffle(i)
        j=list(range(m));rng.shuffle(j)
        R=tuple(tuple(P[x][y] for y in j) for x in i)
        V,W=extract(R)
        assert sorted(zip(V,W))==sorted(zip(L,A))
        nrecover+=1

assert inertia((0,2,0,0),{(0,1):1,(1,2):-1,(2,3):2})==(2,0,2)
assert inertia((0,5,0),{(0,1):1,(1,2):-3})==(1,1,1)
assert inertia((1,1),{(0,1):-1})==(0,1,1)
assert inertia((0,),{})==(0,1,0)

limits=[]
for m in (37,38,39,130,131,132,331,332,333):
    a,r=divmod(m-1,3)
    L=[2*(a+(j<r))+1 for j in range(3)]
    l,u=bracket(L,(Q(1,3),)*3,37)
    q=float((l+u)/2)*m*m/(2*pi*pi)
    assert ((m<100 and .85<q<1.02)
            or (100<=m<300 and .96<q<1.02)
            or (m>=300 and .98<q<1.01)),(m,q)
    limits.append(round(q,7))

# Degenerating macroscopic conductance, collapsed strands, and almost
# balanced geometry are intentionally included; these are not optimizer runs.
m=121
examples=[((79,81,81),("1/10000","4999/10000","1/2")),
          ((1,119,121),("1/2","1/8","3/8")),
          ((1,3,237),("1/20","1/20","9/10")),
          ((57,75,109),("27/100","34/100","39/100"))]
for L,A in examples:
    lo,hi=bracket(L,A,35)
    assert 0<lo<=hi and float(hi)*m*m/(2*pi*pi)<1.03
print(f"PASS {ncert} exact dense-vs-half-tree brackets, {nrecover} shuffled decompositions, "
      f"4 forest inertia controls, {len(limits)} balanced finite diagnostics, 4 degenerate controls")
print("normalized balanced ratios:", *limits)

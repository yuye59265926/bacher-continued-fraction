"""Cold author replay. Put A350 and A348 files beside this script."""
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from math import isqrt
import runpy
here=Path(__file__)
A=runpy.run_path(str(here.with_name("t-tool-2026-floor-nine-quarter.py")))
U=runpy.run_path(str(here.with_name("t-tool-2026-uniform-zero-menu.py")))
raw9,floor,exact4=(A[x] for x in ("raw9","floor_table","exact4"))

H=raw9()
assert sum(x==-1 for row in H for x in row)==20
assert all(x>=-1 for row in H for x in row)
assert U["_psd"]([[3*(i==j)-sum(x*y for x,y in zip(H[i],H[j])) for j in range(9)]
                   for i in range(9)])
assert not U["certify_norm"](H,F(1732,1000))

# Exhaustive residual 5x5 support candidates once high row/col are fixed.
# Local triple filtering forces the 18 permutations of the incompatible core.
normal=set()
for chosen in combinations(range(16),5):
    cells={(k//4+1,k%4+1) for k in chosen}
    if [sum(i==r for i,j in cells) for r in range(1,5)]!=[1,1,1,2]: continue
    if [sum(j==r for i,j in cells) for r in range(1,5)]!=[1,1,1,2]: continue
    if sum(i==4 and j<=3 for i,j in cells)>1: continue
    if sum(j==4 and i<=3 for i,j in cells)>1: continue
    assert (4,4) in cells
    ri=next(i for i,j in cells if i<=3 and j==4)
    cj=next(j for i,j in cells if i==4 and j<=3)
    assert len([(i,j) for i,j in cells if i<=3 and j<=3])==2
    lifts=[i for i in (1,2,3) if i!=ri]+[ri,4]
    rights=[next(j for a,j in cells if a==i) for i in lifts[:2]]+[cj,4]
    normal.add(frozenset((lifts.index(i),rights.index(j)) for i,j in cells))
assert len(normal)==1
assert normal.pop()==frozenset({(0,0),(1,1),(2,3),(3,2),(3,3)})
assert (6-3*F(1733,1000)+1)/2+F(1224,1000)>F(1733,1000)

def add(x,y): return x[0]+y[0],x[1]+y[1]
def scale(x,q): return x[0]*q,x[1]*q
def pair_sum(L):
    out=(F(0),F(0))
    for x in L: out=add(out,x)
    return out

tables=0
for m in range(40,61):
    R=floor(m); f=R["entry"]
    M=[[f(i,j) for j in range(m)] for i in range(m)]
    assert all(sum(x)==1 for x in M)
    assert all(sum(x)==1 for x in zip(*M))
    assert all(x>=0 for row in M for x in row)
    assert sum(x==0 for row in M for x in row)==9*m//4==R["zero_count"]
    tables+=1

modes=0
for m in (4,8,12,16,48,224,228,400):
    E=exact4(m); f=E["entry_numerator"]; den=E["denominator"]
    assert E["optimality_proved"]==(m>=224)
    assert all(f(i,j)==f(j,i) for i in range(m) for j in range(m))
    assert all(pair_sum(f(i,j) for j in range(m))==den for i in range(m))
    assert sum(f(i,j)==(0,0) for i in range(m) for j in range(m))==9*m//4
    def prod(x):
        return [pair_sum(scale(f(i,j),w) for j,w in x.items()) for i in range(m)]
    # Three invariant types, on the numerator matrix.
    U0={i:3 if i%4==0 else -1 for i in range(m)}
    assert prod(U0)==[(0,U0[i]) for i in range(m)]
    V={1:1,2:-1}; a=f(1,2)
    assert prod(V)==[scale(a,-V.get(i,0)) for i in range(m)]
    modes+=2
    if m>=8:
        A0={0:1,4:-1}; V0={1:1,2:1,3:1,5:-1,6:-1,7:-1}
        assert prod(A0)==[(-V0.get(i,0),0) for i in range(m)]
        assert prod(V0)==[(-3*A0.get(i,0),0) for i in range(m)]
        modes+=2

def sqrt_interval(x,d=10**8):
    x=F(x); k=isqrt(x.numerator*d*d//x.denominator)
    return F(k,d),F(k+1,d)
slo,shi=sqrt_interval(3)
assert (224*shi/(224-4+shi))**2<F(49,16)
assert 1-2*shi*F(1,4)-F(2,16)>0
checks=0
for m in (224,225,228,240,400,512):
    lo,hi=0,0
    for h in range(m//4,m//3+1):
        q=F(h,m)
        a,b=sqrt_interval((1-3*q)*(1-q))
        nlo,nhi=(1-b)/q,(1-a)/q
        if h!=m//4: assert nlo>hi
        lo,hi=nlo,nhi
        checks+=1

print("PASS raw9 exact PSD; unique normalized 5x5 residual mask;",
      tables,"floor budget tables;",modes,"exact algebraic mode checks;",checks,
      "finite monotonicity/threshold checks.")

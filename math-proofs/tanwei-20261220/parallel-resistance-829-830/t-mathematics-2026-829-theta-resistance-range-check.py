"""Cold replay of #829; place A352 next to this file (standard library)."""
from fractions import Fraction as F
from pathlib import Path
from random import Random
import runpy
A=runpy.run_path(str(Path(__file__).with_name("t-tool-2026-theta-resistance-range.py")))
solve,rb,share=(A[x] for x in ("solve","resistor_box","share_box"))
rng=Random(829352)
contains=lambda a,x:a[0]<=x<=a[1]

def known(paths):
    paths=[tuple(map(F,p)) for p in paths]
    S=[sum(p) for p in paths]
    T=1/sum(1/s for s in S)
    out=[]
    for p,s in zip(paths,S):
        a=T/s
        D=T/(a*(1-a))
        out.append(tuple(x*(1-x/D) for x in p))
    return T,tuple(out)

def solve_exact(A,b):
    B=[list(row)+[rhs] for row,rhs in zip(A,b)]
    n=len(B)
    for j in range(n):
        i=next(i for i in range(j,n) if B[i][j])
        B[j],B[i]=B[i],B[j]
        d=B[j][j]; B[j]=[v/d for v in B[j]]
        for i in range(n):
            if i!=j and B[i][j]:
                d=B[i][j]; B[i]=[v-d*w for v,w in zip(B[i],B[j])]
    return [row[-1] for row in B]

def laplace_check(paths,T,obs):
    edges=[]; n=2
    for p in paths:
        L=[0]+list(range(n,n+len(p)-1))+[1]
        n+=len(p)-1
        edges.append(list(zip(L,L[1:],map(F,p))))
    A=[[F(0)]*n for _ in range(n)]
    for P in edges:
        for i,j,R in P:
            g=1/R
            A[i][i]+=g; A[j][j]+=g; A[i][j]-=g; A[j][i]-=g
    Ar=[row[:-1] for row in A[:-1]]
    def query(i,j):
        b=[F(k==i)-F(k==j) for k in range(n-1)]
        x=solve_exact(Ar,b)+[F(0)]
        return x[i]-x[j]
    assert query(0,1)==T
    for P,q in zip(edges,obs):
        assert tuple(query(i,j) for i,j,_ in P)==q

# The all-cycle inequalities can hold, but global compatibility can fail.
bad=((9,1),(F(9,2),F(9,2)),(F(9,2),F(9,2)))
for i,p in enumerate(bad):
    for q in bad[:i]:
        data=p+q
        assert 2*max(data)<sum(data)
d=solve(bad); assert d["kind"]=="infeasible" and d["sum"]==(F(8,5),F(8,5))
d=solve(((9,1),(6,6),(6,6)))
assert d["kind"]=="infeasible" and d["sum"]==(1,1)
d=solve(((1,1),(100,1)))
assert d["kind"]=="infeasible" and d["reason"]=="local bounds"
d=solve(((1,1),(1,1),(1,1)),steps=20)
assert d["kind"]=="feasible" and contains(d["terminal"],1)
assert all(contains(a,F(3,2)) for p in rb(((1,1),(1,1),(1,1)),d) for a in p)
d=solve(((F(3,2),),(1,1),(1,1)))
assert d["kind"]=="infeasible" and d["sum"]==(F(6,5),F(6,5))
d=solve(((F(4,3),),(1,1),(1,1)))
assert d["kind"]=="infeasible" and d["sum"]==(1,1)

# Mixed lengths, cycles, a true chord, genuinely dominant edges.
cases=[((1,),(1,2,3),(3,4)),((9,1,1),(7,1),(1,1,1,1)),
       ((1,1,1),(1,1,1)),((1,2,7,1),(7,2)),((1,10**3),(1,1),(1,4)),
       ((1,2,3),(4,5),(6,7,8)),((2,),(13,1,1),(8,3))]
for _ in range(10):
    cases.append(tuple(tuple(F(rng.randrange(1,21),rng.randrange(1,6))
                             for _ in range(rng.randrange(2,6)))
                       for _ in range(rng.randrange(2,5))))
nx=0
for P in cases:
    T,obs=known(P)
    laplace_check(P,T,obs)
    d=solve(obs,steps=24,cap=192)
    assert d["kind"]=="feasible", (P,d)
    assert contains(d["terminal"],T)
    assert d["terminal"][1]-d["terminal"][0]<(max(map(sum,obs))+1)/10**3
    for raw,boxes in zip(P,rb(obs,d,steps=48)):
        assert all(contains(a,F(x)) for a,x in zip(boxes,raw)), (P,d,raw,boxes)
        nx+=len(raw)

samples=0
for P in ((5,4,2),(7,1,2,1),(4,4,4,4),(3,7)):
    L,U=A["limits"](P); a=F(-1)
    assert share(P,L)==(0,0) and share(P,U)==(1,1)
    for k in range(1,20):
        b=share(P,L+(U-L)*F(k,20),steps=34)
        assert b[0]>a>=-1 and 0<b[0]<=b[1]<1
        a=b[1]; samples+=1
print("PASS",len(cases),"exact Laplacian/reconstruction instances;",nx,"edge boxes;",
      samples,"path monotonic windows; local-compatible negative, equality, chord and upper/lower endpoints.")

#!/usr/bin/env python3
"""Author cold replay for #816/A339, standard library."""
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path
from random import Random
from runpy import run_path

T=run_path(str(Path(__file__).with_name("t-tool-2026-split-column-garbling.py")))
canon,gram,psd,bopt,tw,split,gadget=[T[s] for s in (
    "canonicalize","gram","psd","binary_opt","threshold_witness","splitcols",
    "three_partition_instance")]
rng=Random(816339)


def sums(P):
    return tuple(map(sum,P)),tuple(map(sum,zip(*P)))


def matmult(A,B):
    return tuple(tuple(sum(A[i][k]*B[k][j] for k in range(len(B)))
                       for j in range(len(B[0]))) for i in range(len(A)))


def validate(P,P1,K):
    p,q=sums(P)
    assert sums(P1)==(p,q)
    assert all(sum(row)==1 and min(row)>=0 for row in K)
    assert matmult((q,),K)==(q,)
    assert matmult(P,K)==P1
    m,n=len(p),len(q)
    g0,g1=gram(P),gram(P1)
    c=tuple(tuple(P[i][j]/q[j] for j in range(n)) for i in range(m))
    c1=tuple(tuple(P1[i][j]/q[j] for j in range(n)) for i in range(m))
    for i in range(m):
        for j in range(m):
            d=sum(q[x]*K[x][y]*(c[i][x]-c1[i][y])*(c[j][x]-c1[j][y])
                  for x in range(n) for y in range(n) if K[x][y])
            assert g0[i][j]-g1[i][j]==d


nker=0
while nker<420:
    m,n=rng.randint(2,5),rng.randint(2,8)
    r=rng.randrange(n+1)
    E=set(rng.sample(range(n),rng.randrange(r+1)))
    M=[[0]*n for i in range(m)]
    for j in range(n):
        k=rng.randint(1,m) if j in E else 1
        for i in rng.sample(range(m),k):
            M[i][j]=rng.randint(1,11)
    if not all(map(sum,M)):
        continue
    s=sum(map(sum,M))
    P=tuple(tuple(Q(x,s) for x in row) for row in M)
    P1,K,C=canon(P,r)
    validate(P,P1,K)
    assert set(split(P1))<=set(C)
    q=sums(P)[1]
    assert len(C)==r and all(q[j]>=q[k] for j in C for k in range(n) if k not in C)
    if C:
        V=[tuple(row[j]/q[j] for row in P1) for j in C]
        assert all(v==V[0] for v in V)
    nker+=1

ngeneric=0
for _ in range(100):
    A=(Q(1,2),Q(1,2),Q(0))
    B=(Q(0),Q(0),Q(1))
    X=(Q(1,5),Q(2,5),Q(2,5))
    n=rng.randint(4,8)
    w=[rng.randint(1,11) for j in range(n)]
    q=tuple(Q(x,sum(w)) for x in w)
    r=rng.randrange(1,n-1)
    E=set(rng.sample(range(n),r))
    laws=[X if j in E else (A if j%2 else B) for j in range(n)]
    P=tuple(tuple(q[j]*laws[j][i] for j in range(n)) for i in range(3))
    R,K,C=canon(P,r,E)
    validate(P,R,K)
    assert all(tuple(row[j]/q[j] for row in R) in (A,B)
               for j in range(n) if j not in C)
    ngeneric+=1


def independent_all(p,q,r):
    """All permission sets and all assignments; directly fill by totals."""
    m,n=len(p),len(q)
    for E in combinations(range(n),r):
        pool=sum((q[j] for j in E),Q(0))
        O=tuple(j for j in range(n) if j not in E)
        for lab in product(range(m),repeat=len(O)):
            P=[[Q(0)]*n for _ in range(m)]
            for i,j in zip(lab,O):
                P[i][j]=q[j]
            rem=[p[i]-sum(P[i]) for i in range(m)]
            if min(rem)<0:
                continue
            if pool:
                for j in E:
                    for i in range(m):
                        P[i][j]=rem[i]*q[j]/pool
            yield P


def dist(v):
    s=sum(v)
    return tuple(Q(x,s) for x in v)


nbin=0
for _ in range(170):
    n=rng.randint(1,7)
    p=dist([rng.randint(1,12),rng.randint(1,12)])
    q=dist([rng.randint(1,12) for _ in range(n)])
    r=rng.randint(0,n)
    ans=bopt(p,q,r)
    V=(sum(((x-p[0]*y)**2/y for x,y in zip(M[0],q)),Q(0))/(p[0]*p[1])
       for M in independent_all(p,q,r))
    assert (None if ans is None else ans[0])==min(V,default=None)
    if ans:
        assert sums(ans[1])==(p,q)
        assert len(split(ans[1]))<=r
    nbin+=1


def det(A):
    k=len(A)
    Z=[list(row) for row in A]
    ret=Q(1)
    for i in range(k):
        j=next((j for j in range(i,k) if Z[j][i]),None)
        if j is None:
            return Q(0)
        if j!=i:
            Z[j],Z[i]=Z[i],Z[j]
            ret=-ret
        p=Z[i][i]
        ret*=p
        for j in range(i+1,k):
            a=Z[j][i]/p
            for x in range(i+1,k):
                Z[j][x]-=a*Z[i][x]
    return ret


def principal(M,a):
    p,q=sums(M)
    n=len(p)
    X=[[a*(p[i] if i==j else 0)+(1-a)*p[i]*p[j]
        -sum(M[i][l]*M[j][l]/q[l] for l in range(len(q)))
        for j in range(n)] for i in range(n)]
    return all(det([[X[i][j] for j in S] for i in S])>=0
               for k in range(1,n+1) for S in combinations(range(n),k))


ngen=0
for _ in range(130):
    m,n=rng.randint(2,4),rng.randint(2,5)
    p=dist([rng.randint(1,8) for _ in range(m)])
    q=dist([rng.randint(1,8) for _ in range(n)])
    r=rng.randrange(n+1)
    a=rng.choice([Q(0),Q(1,5),Q(1,3),Q(1,2),Q(4,5),Q(1)])
    w=tw(p,q,r,a)
    assert (w is not None)==any(principal(P,a) for P in independent_all(p,q,r))
    if w is not None:
        assert principal(w,a)
    ngen+=1


def exact_triples(a,B):
    if not a:
        return True
    for i,j in combinations(range(1,len(a)),2):
        if a[0]+a[i]+a[j]==B and exact_triples(
            tuple(x for k,x in enumerate(a) if k not in {0,i,j}),B):
            return True
    return False


yes=no=0
for m in (2,3):
    y=z=0
    for B in range(8,25):
        vals=[a for a in range(1,B) if B<4*a<2*B]
        for a in combinations_with_replacement(vals,3*m):
            if sum(a)!=m*B:
                continue
            e=exact_triples(a,B)
            if (e and y>=20) or (not e and z>=20):
                continue
            p,q,t=gadget(a,B)
            ans=tw(p,q,1,t)
            assert (ans is not None)==e
            if e:
                assert principal(ans,t)
                y+=1
            else:
                z+=1
            if y==20 and z==20:
                break
        if y==20 and z==20:
            break
    assert y==20 and z==20,(m,y,z)
    yes+=y
    no+=z

P=tuple(tuple(Q(x,100) for x in row) for row in ((45,0,0),(0,29,0),(0,2,24)))
V,K,C=canon(P,1)
validate(P,V,K)
assert C==(0,) and split(P)==(1,) and split(V)==(0,)
assert sum(x>0 for row in P for x in row)==4
assert sum(x>0 for row in V for x in row)==5
p,q=sums(P)
assert all(sum(x>0 for row in A for x in row)>=5
           for A in independent_all(p,q,1)
           if all(sum(row[j]>0 for row in A)==1 for j in (1,2)))
# Same canonical pool, but no Blackwell least feasible coupling.
C1=tuple(tuple(Q(x,100) for x in row) for row in ((25,0,25),(15,35,0)))
C2=tuple(tuple(Q(x,100) for x in row) for row in ((15,35,0),(25,0,25)))
assert sums(C1)==sums(C2)==((Q(1,2),Q(1,2)),(Q(2,5),Q(7,20),Q(1,4)))
def probe(M,hi):
    q=sums(M)[1]
    return sum(y*max(0,x/y-Q(9,10) if hi else Q(1,10)-x/y)
               for x,y in zip(M[0],q))
assert probe(C1,True)<probe(C2,True) and probe(C1,False)>probe(C2,False)
# Spectral test must not assume strict positivity of the Schur pivots.
assert psd(((0,0),(0,1))) and not psd(((0,1),(1,1)))
print(f"PASS {nker} mass-preserving kernels, {ngeneric} common-law cases, "
      f"{nbin} binary optima, {ngen} general threshold cases, "
      f"{yes+no} 3-partition round trips ({yes} YES, {no} NO), support, no-least and PSD controls")

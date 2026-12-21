"""Cold replay #814/A337; same-directory A335, independently compare global cuts."""
from fractions import Fraction as F
from itertools import combinations,product
from pathlib import Path
from random import Random
from runpy import run_path

N=run_path(str(Path(__file__).with_name("t-tool-2026-ultrametric-verification-design.py")))
V=N["Verifier"]
audit,minimum,multi,weighted=(N[n] for n in ("audit","minimum_unweighted","connected_multigraph","cheapest_no_faults"))

def matrix(n,v):
    u=[[0]*n for _ in range(n)]
    for (i,j),x in zip(combinations(range(n),2),v):
        u[i][j]=u[j][i]=x
    return u

def ultras(n, alphabet):
    for v in product(alphabet,repeat=n*(n-1)//2):
        u=matrix(n,v)
        if all(u[i][j]<=max(u[i][k],u[k][j])
               for i,j in combinations(range(n),2) for k in range(n)):
            yield u

def strength(n,C):
    return min(sum(w for (a,b),w in C.items()
               if ((mask>>a)&1)!=((mask>>b)&1))
               for mask in range(1,(1<<n)-1) if mask&1)

def brute_weight(u,tau,price):
    S=list(price)
    best=None
    for mask in range(1<<len(S)):
        P={e:1 for i,e in enumerate(S) if mask>>i&1}
        c=sum(price[e] for e in P)
        if best is not None and c>=best:
            continue
        if V(u,tau,P).global_margin().cost>=1:
            best=c
    return best

def compositions(m,B):
    if m==1:
        yield (B,)
    else:
        for r in range(B+1):
            for sub in compositions(m-1,B-r):
                yield (r,)+sub

def run():
    rng=Random(814)
    mg=0
    for m in range(2,12):
        for R in range(1,13):
            C=multi(m,R)
            assert strength(m,C)==R
            assert sum(C.values())==(m-1 if R==1 else (R*m+1)//2)
            mg+=1
    panels=0
    for u in ultras(4,(1,2,3)):
        E=tuple(combinations(range(4),2))
        for tau in (F(0),F(1,2),F(1),F(5,4),F(3)):
            for R in (1,2,4):
                P,c=minimum(u,tau,R)
                assert sum(P.values())==c
                assert not audit(u,tau,R,P)
                assert V(u,tau,P).global_margin().cost>=R
                panels+=1
                e=rng.choice(E)
                Q={**P,e:max(0,P.get(e,0)-1)}
                if P.get(e,0):
                    assert audit(u,tau,R,Q)
                    assert V(u,tau,Q).global_margin().cost<R
                    panels+=1
                Z={e:rng.randrange(0,5) for e in E}
                assert (not audit(u,tau,R,Z))==(V(u,tau,Z).global_margin().cost>=R)
                panels+=1
    brute=0
    for u in ultras(3,(1,2)):
        for R in (1,2,3,4):
            for tau in (F(0),F(1,2),F(1),F(2)):
                P,c=minimum(u,tau,R)
                assert not audit(u,tau,R,P)
                for x in compositions(3,c-1):
                    Q=dict(zip(combinations(range(3),2),x))
                    assert V(u,tau,Q).global_margin().cost<R
                brute+=1
    costs=0;impossible=0
    for _ in range(70):
        u=rng.choice(list(ultras(4,(1,2,3))))
        tau=rng.choice((F(0),F(1,2),F(1),F(3)))
        price={e:F(rng.randrange(0,11),3) for e in combinations(range(4),2)
               if rng.randrange(4)}
        ans=brute_weight(u,tau,price)
        try:
            P,c=weighted(u,tau,price)
        except ValueError:
            assert ans is None
            impossible+=1
        else:
            assert c==ans
            assert V(u,tau,P).global_margin().cost>=1
            costs+=1
    u=((0,2,3,3),(2,0,3,3),(3,3,0,2),(3,3,2,0))
    assert [minimum(u,t,1)[1] for t in (0,F(1,2),3)]==[3,6,3]
    assert [minimum(u,t,3)[1] for t in (0,F(1,2),3)]==[9,18,9]
    # No-repeat obstruction despite feasibility: children sizes 1,1,1,5.
    # Inner K5 costs 10; root must use >=9, not ceil(4*4/2)=8 as with repeats.
    u=[[0 if i==j else 1 if min(i,j)>=3 else 2 for j in range(8)] for i in range(8)]
    assert minimum(u,2,4)[1]==18
    no_repeat={e:1 for e in combinations(range(3,8),2)}
    no_repeat.update({e:1 for e in combinations(range(3),2)})
    no_repeat.update({(a,b):1 for a in range(3) for b in (3,4)})
    assert len(no_repeat)==19 and not audit(u,2,4,no_repeat)
    assert V(u,2,no_repeat).global_margin().cost==4
    print("PASS #814/A337:",mg,"exhaustive local cut checks;",panels,
          "global-margin panel cross-checks;",brute,"brute exact counts;",
          costs,"weighted optima;",impossible,"unavailable panel controls;",
          "nonmonotone tolerance and no-repeat obstruction")

if __name__=="__main__":
    run()

"""Author cold replay for #913/A436: Python stdlib, no older dependencies."""
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from runpy import run_path
from collections import defaultdict
import random

TOOL="t-tool-2026-tree-product-split-cone-certificates.py"


def symmetric_from(n,f):
    return tuple(tuple(F(0) if i==j else F(f(i,j)) for j in range(n)) for i in range(n))


def rooted_dist(M,v):
    e,m=M.rooted_tree(v)
    G=defaultdict(list)
    for a,b,w in e:
        G[a].append((b,w));G[b].append((a,w))
    R={}
    for a in set(m):
        q=[(a,-1,F(0))]
        for i,p,d in q:
            R[a,i]=d
            q.extend((j,i,d+c) for j,c in G[i] if j!=p)
    return tuple(tuple(R[a,b]**2 for b in m) for a in m)


def chain_vector(M,f):
    levels=sorted(set(f))
    sides=M.sides()
    v=[F(0)]*len(M)
    for a,b in zip(levels,levels[1:]):
        S=tuple(i for i,x in enumerate(f) if x>=b)
        if 0 in S:
            S=tuple(i for i in range(M.n) if i not in S)
        v[sides.index(S)]=b-a
    return tuple(v)


def main():
    A=run_path(str(Path(__file__).with_name(TOOL)))
    Menu,psd=A["Menu"],A["psd"]
    P=Menu(5,[(i,(i+1)%5) for i in range(5)])
    cyclic=lambda i,j: (i-j)%5 in (1,4)
    assert all(len(N)==2 for N in P.graph)
    Q=tuple(tuple(F(1) if i==j else (F(3,5) if j in P.graph[i] else F(0))
                  for j in range(5)) for i in range(5))
    assert psd(Q) and P.triangle_free_factorization(Q)["status"]=="no"
    D=P.project(Q)
    assert D==symmetric_from(5,lambda i,j: F(16,5) if cyclic(i,j) else F(38,5))
    cut=symmetric_from(5,lambda i,j: 7 if cyclic(i,j) else -3)
    R=P.dual_min(cut)
    assert R["min"]==0 and len(R["support"])==2 and R["supports"]==10
    assert P.box_upper(cut,D,D)==-2
    def scale(D,w): return tuple(tuple(w*v for v in r) for r in D)
    assert P.box_upper(cut,D,scale(D,F(101,100)))<0
    assert P.box_upper(cut,D,scale(D,F(57,56)))==0
    pos=[]
    for i,j in combinations(range(5),2):
        if j in P.graph[i]:
            pos.append((F(19,35),tuple(F(k in (i,j)) for k in range(5))))
    E=P.from_factors(pos)
    assert E==symmetric_from(5,lambda i,j: F(114,35) if cyclic(i,j) else F(38,5))
    assert P.triangle_free_factorization(P.factor_gram(pos))["status"]=="yes"

    # Unrestricted line factors compute the same D, not just a close matrix.
    U=Menu(5)
    f=(0,0,1,2,1);g=(1,0,0,0,0)
    factors=[]
    for v,w in ((f,F(11,15)),(g,F(2,15))):
        for k in range(5):
            factors.append((w,chain_vector(U,v[k:]+v[:k])))
    assert U.from_factors(factors)==D
    assert U.dual_min(cut)["min"]<0

    # Independently verify one factor by traversing a realized laminar tree.
    rng=random.Random(913436)
    supports=tuple(U.supports())
    for t in range(160):
        I=rng.choice(supports)
        v=tuple(F(rng.randint(1,9),rng.randint(1,9)) if i in I else F(0)
                for i in range(len(U)))
        assert U.from_factors([(1,v)])==rooted_dist(U,v)
    for t in range(120):
        factors=[]
        for s in range(10):
            I=rng.choice(tuple(P.supports()))
            v=tuple(F(rng.randint(1,9),rng.randint(1,7)) if i in I else F(0)
                    for i in range(len(P)))
            factors.append((F(rng.randint(1,5),3),v))
        Q=P.factor_gram(factors)
        G=P.triangle_free_factorization(Q)
        assert G["status"]=="yes" and P.factor_gram(G["factors"])==Q

    # Arbitrary support graphs become injective distance projections.
    GM,PR=A["graph_split_menu"],A["private_recover"]
    edges=tuple((i,j) for i,j in combinations(range(5),2) if j in P.graph[i])
    J,private,shared=GM(5,edges)
    Q=tuple(tuple(F(1) if i==j else (F(3,5) if j in P.graph[i] else F(0))
                  for j in range(5)) for i in range(5))
    Z=J.project(Q)
    assert J.n==11 and len(shared)==5 and PR(Z,private)==Q
    assert J.triangle_free_factorization(PR(Z,private))["status"]=="no"
    assert all(row[i]==0 and all(row[j]>0 for j in range(len(row)) if j!=i)
               for i,row in enumerate(Z))
    for t in range(48):
        m=3+t%5
        edges=tuple(e for e in combinations(range(m),2) if rng.randrange(2))
        J,private,shared=GM(m,edges)
        assert all((j in J.graph[i])==((i,j) in edges)
                   for i,j in combinations(range(m),2))
        Q=tuple(tuple(F(m) if i==j else F(1) if j in J.graph[i] else F(0)
                      for j in range(m)) for i in range(m))
        assert psd(Q) and PR(J.project(Q),private)==Q

    # All splits on four labels: a genuine global negative (not menu-specific).
    X=Menu(4)
    stress=symmetric_from(4,lambda i,j: -1 if i//2==j//2 else 1)
    bad=symmetric_from(4,lambda i,j: 4 if i//2==j//2 else 1)
    assert X.dual_min(stress)["min"]==0
    assert X.box_upper(stress,bad,bad)==-4
    # A negative stationary certificate is an actual compatible normalized tree factor.
    for t in range(30):
        v={(i,j):F(rng.randint(-7,8),rng.randint(1,3)) for i,j in P.pairs}
        z=symmetric_from(5,lambda i,j:v[min(i,j),max(i,j)])
        res=P.dual_min(z)
        c=P.from_factors([(1,res["factor"])])
        assert sum(res["factor"])==1 and P.box_upper(z,c,c)==res["min"]
    # Fail closed on a triangle in the *positive* matrix support, and invalid sparse lift.
    W=Menu(4,[(1,),(2,),(3,)])
    assert W.triangle_free_factorization([[1]*3]*3)["status"]=="unknown"
    try: P.factor_gram([(1,(1,1,0,0,0))])
    except ValueError: pass
    else: raise AssertionError("incompatible pair")
    print("PASS: 160 laminar-tree comparisons, 120 exact sparse CP decompositions,")
    print("30 copositive witnesses, 48 injective graph transfers, C5 gap 57/56 and global control.")


if __name__=="__main__":
    main()

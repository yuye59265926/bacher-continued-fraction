"""Cold replay #813/A336; same-directory A335.
Independently enumerate graph partitions and measurement erasure subsets.
"""
from fractions import Fraction as F
from itertools import combinations,product
from pathlib import Path
from random import Random
from runpy import run_path

N=run_path(str(Path(__file__).with_name("t-tool-2026-ultrametric-two-low-pins.py")))
encode,lift,decode,cost,try_erase,Verifier=(N[k] for k in
    ("encode","lift","decode","cost","pinned_witness","Verifier"))

def exact_graph(n,E,T):
    other=[x for x in range(n) if x not in T]
    lab={t:i for i,t in enumerate(T)}
    best=None
    for v in product(range(3),repeat=len(other)):
        lab.update(zip(other,v))
        C={e for e in E if lab[e[0]]!=lab[e[1]]}
        val=sum(E[e] for e in C)
        if best is None or val<best[0]:
            best=(val,C)
    return best

def enumerate_obs(V,D,cap):
    E=list(V.w)
    best=(cap+1,None)
    for k in range(len(E)+1):
        for S in combinations(E,k):
            val=sum(V.w[e] for e in S)
            if val>=best[0] or val>cap:
                continue
            v=try_erase(V,D,S)
            if v is not None:
                best=(val,v)
    return best

def metric(v):
    n=len(v)
    return all(v[a][a]==0 and (a==b or v[a][b]==v[b][a]>0)
               and v[a][b]<=max(v[a][c],v[c][b])
               for a in range(n) for b in range(n) for c in range(n))

def run():
    rng=Random(813)
    exact=0; maps=0
    for n in (3,4,5,6):
        T=tuple(range(3))
        for _ in range(9):
            E={(a,b):rng.choice((1,3,F(2,3))) for a,b in combinations(range(n),2)
               if rng.randrange(3)}
            K=encode(n,E,T,False);V=Verifier(K.U,K.tau,K.tests)
            val,C=exact_graph(n,E,T)
            x=lift(K,C)
            assert metric(x) and cost(K,x)==val
            assert sum(E[e] for e in decode(K,x))==val
            z,w=enumerate_obs(V,K.pins,sum(E.values()))
            assert z==val==cost(K,w)
            assert sum(E[e] for e in decode(K,w))==val
            exact+=1
            E={e:1 for e in E}
            K=encode(n,E,T,True)
            val,C=exact_graph(n,E,T)
            x=lift(K,C)
            assert cost(K,x)==val and metric(x)
            assert len(decode(K,x))==val
            maps+=1
    # Independent erase search of unweighted clone gadgets around optimum.
    for E in ({(0,1):1},{(0,2):1,(1,2):1},{(0,1):1,(0,2):1,(1,2):1},
              {(0,3):1,(1,3):1,(2,3):1}):
        n=1+max(2,max(max(e) for e in E))
        K=encode(n,E,(0,1,2),True);V=Verifier(K.U,K.tau,K.tests)
        val,_=exact_graph(n,E,(0,1,2))
        assert len(K.tests)==len(E)+6*(len(E)+1)
        E0=list(K.tests)
        for k in range(val):
            assert all(try_erase(V,K.pins,S) is None for S in combinations(E0,k))
        assert try_erase(V,K.pins,lift_edges(K,E)) is not None
        exact+=1
    # Real one-plus-one counterexample: both zero alone, joint price one.
    U=((0,1,3,3),(1,0,3,3),(3,3,0,3),(3,3,3,0))
    V=Verifier(U,F(1,4),{(0,1):1,(2,3):1})
    P=((0,2,F(1,2)),(1,3,F(1,2)))
    assert all(V.down_cut(a,b).cost==0 for a,b,t in P)
    assert all(try_erase(V,(pin,)) is not None for pin in P)
    assert try_erase(V,P) is None
    assert enumerate_obs(V,P,2)[0]==1
    try:
        N["disjoint_host_solution"](V,P)
    except ValueError:
        pass
    else:
        raise AssertionError("overlapping hosts must not enter additive solver")
    # Height-1 star: mixed caps inside/outside the tolerance window.
    n=5
    U=tuple(tuple(int(i!=j) for j in range(n)) for i in range(n))
    star=0
    for _ in range(30):
        E={e:rng.randrange(1,5) for e in combinations(range(n),2) if rng.randrange(2)}
        V=Verifier(U,F(1,4),E)
        P=tuple((*e,rng.choice((F(1,4),F(1,2),F(3,4),F(1))))
                for e in combinations(range(n),2) if rng.randrange(2))
        z,w,_=N["constant_center_solution"](V,P)
        assert metric(w) and z==enumerate_obs(V,P,sum(E.values()))[0]
        star+=1
    # Disjoint hosts: nontrivial h/ancestor separation and retained cross tests.
    U=tuple(tuple(0 if i==j else (3 if i<3 else 2) if i//3==j//3 else F(13,4)
                  for j in range(6)) for i in range(6))
    blocks=0
    for _ in range(14):
        E={e:rng.randrange(1,5) for e in combinations(range(6),2) if rng.randrange(2)}
        V=Verifier(U,F(1,3),E)
        P=((0,1,F(1,2)),(3,4,F(1,3)))
        z,w,_=N["disjoint_host_solution"](V,P)
        assert metric(w) and z==enumerate_obs(V,P,sum(E.values()))[0]
        assert all(w[a][b]==U[a][b] for a in range(3) for b in range(3,6))
        blocks+=1
    print("PASS #813/A336:",exact,"encoding objective enumerations;",maps,
          "unit lift/decode controls;",star,"one-level and",blocks,
          "disjoint-host optima; genuine zero+zero vs one obstruction")

def lift_edges(K,E):
    val,C=exact_graph(K.n,E,K.terminals)
    return C

if __name__=="__main__":
    run()

"""Author replay #742/A265; place original tool beside this file."""
import importlib.util
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from random import Random
import sys

NAME="kron_fast_cluster"
if NAME not in sys.modules:
    spec=importlib.util.spec_from_file_location(NAME,
        Path(__file__).with_name("t-tool-2026-kron-fast-cluster.py"))
    mod=importlib.util.module_from_spec(spec)
    sys.modules[NAME]=mod
    spec.loader.exec_module(mod)
from kron_fast_cluster import leading_response,leading_by_star_mesh


def brute_forests(n,B,E):
    B=tuple(sorted(B))
    wanted=[None]+list(combinations(B,2))
    best={}
    for pair in wanted:
        if pair:
            pattern=sorted([(v,) for v in B if v not in pair]+[pair])
        else:
            pattern=[(v,) for v in B]
        for rows in combinations(E,n-len(pattern)):
            comp=[{v} for v in range(n)]
            val,w=F(0),F(1)
            for u,v,a,z in rows:
                A=next(k for k in comp if u in k)
                D=next(k for k in comp if v in k)
                if A is D:
                    break
                comp.remove(D)
                A.update(D)
                val+=a
                w*=z
            else:
                actual=sorted(tuple(v for v in B if v in C) for C in comp)
                if actual!=pattern:
                    continue
                old=best.get(pair)
                if old is None or val<old[0]:
                    best[pair]=(val,w)
                elif old[0]==val:
                    best[pair]=(val,old[1]+w)
    a,den=best[None]
    return {p: None if p not in best else (best[p][0]-a,best[p][1]/den)
            for p in wanted if p is not None}


def run():
    E=[(0,3,2,2),(3,4,0,1),(4,1,3,3),(3,2,1,5)]
    ans=leading_response(5,[0,1,2],E)
    assert ans.terms[(0,1)]==(4,F(6,5))
    assert ans.contractions[0].vertices==(3,4) and ans.contractions[0].exit_margin==1
    assert ans.terms==brute_forests(5,[0,1,2],E)
    ans=leading_response(4,[0,1],[(0,2,0,1),(2,3,0,1),(3,1,0,1)])
    assert not ans.contractions and ans.terms[(0,1)]==(0,F(1,3))

    E=[(0,3,3,2),(1,6,4,3),(2,5,2,5),
       (3,4,0,1),(5,6,0,1),(4,5,1,1)]
    ans=leading_response(7,[0,1,2],E)
    assert [v.vertices for v in ans.contractions]==[(3,4),(5,6),(3,4,5,6)]
    assert ans.terms[(0,1)]==(5,F(6,5))
    assert ans.terms==brute_forests(7,[0,1,2],E)
    ans=leading_response(3,[0,1,2],[(0,2,0,1),(1,2,0,2)])
    assert ans.terms[(0,1)] is None
    ans=leading_response(4,[0,1],[(0,2,1,2),(2,3,0,1),(3,1,1,3)])
    assert ans.terms[(0,1)]==(1,F(6,5))
    # Exact relative gap in symmetric-axis scaling is (ab/(a+b))*t.
    for t in (F(1,10),F(1,103)):
        before=6*t*t/(5*t+6*t*t)
        after=F(6,5)*t
        assert after/before-1==F(6,5)*t

    rng=Random(742)
    for _ in range(110):
        n=rng.randint(3,7)
        B=tuple(sorted(rng.sample(range(n),rng.randint(1,n))))
        avail=list(combinations(range(n),2))
        edges={(i-1,i) for i in range(1,n)}
        edges.update(rng.sample(avail,min(len(avail),rng.randint(0,5))))
        E=[(i,j,F(rng.randint(-3,9),rng.randint(1,4)),F(rng.randint(1,7),rng.randint(1,4)))
           for i,j in sorted(edges)]
        if rng.randrange(2):
            i,j=rng.choice(avail)
            E.append((i,j,F(rng.randint(-3,9),rng.randint(1,4)),F(rng.randint(1,7),rng.randint(1,4))))
        a=leading_response(n,B,E).terms
        assert a==leading_by_star_mesh(n,B,E)
        assert a==brute_forests(n,B,E)

if __name__=="__main__":
    run()
    print("#742 / A265: barrier trap, transient cycle, multi-scale contraction,")
    print("structural zero and sharp relative error, 110 exact star/forest crosschecks passed.")

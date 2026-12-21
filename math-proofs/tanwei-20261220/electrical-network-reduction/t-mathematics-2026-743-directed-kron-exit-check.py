"""Author replay #743 / A266; place original tool beside this file."""
from fractions import Fraction as F
import importlib.util
from itertools import product
from pathlib import Path
from random import Random
import sys

NAME="directed_kron_exit"
if NAME not in sys.modules:
    spec=importlib.util.spec_from_file_location(NAME,
        Path(__file__).with_name("t-tool-2026-directed-kron-exit.py"))
    mod=importlib.util.module_from_spec(spec)
    sys.modules[NAME]=mod
    spec.loader.exec_module(mod)
from directed_kron_exit import (directed_leading_response,directed_star_mesh,
    reflecting_exit)


def plus(x,y):
    return y if x is None or y[0]<x[0] else (
        x if x[0]<y[0] else (x[0],x[1]+y[1]))


def brute_directed(n,BB,arcs):
    """Enumerate all oriented outgoing forests for independent hitting values."""
    B=set(BB)
    I=sorted(set(range(n))-B)
    by={v:[] for v in range(n)}
    for u,v,a,w in arcs:
        by[u].append((v,F(a),F(w)))
    den=None
    hs={}
    for rows in product(*(by[v] for v in I)):
        jump={v:e[0] for v,e in zip(I,rows)}
        wt=F(1)
        cost=F(0)
        for v,a,w in rows:
            wt*=w
            cost+=a
        roots={}
        for v in I:
            used=set()
            u=v
            while u not in B and u not in used:
                used.add(u)
                u=jump[u]
            if u not in B:
                break
            roots[v]=u
        else:
            den=plus(den,(cost,wt))
            for v,j in roots.items():
                hs[v,j]=plus(hs.get((v,j)),(cost,wt))
    ans={}
    for i,j in product(B,B):
        if i==j:
            continue
        w=None
        for v,a,b in by[i]:
            if v==j:
                w=plus(w,(a,b))
            elif (v,j) in hs:
                c,d=hs[v,j]
                w=plus(w,(a+c-den[0],b*d/den[1]))
        ans[i,j]=w
    return ans


def run():
    e=[(0,3,3,2),(3,4,0,2),(4,3,0,1),(3,2,1,5),(4,1,2,3)]
    r=directed_leading_response(5,[0,1,2],e)
    assert r.terms[(0,1)]==(4,F(12,5))
    assert r.terms[(1,0)] is None
    assert r.aggregation[0].reflecting_limit==(F(1,2),F(1,2))
    assert r.aggregation[0].escape_exponent==1
    assert r.terms==directed_star_mesh(5,[0,1,2],e)==brute_directed(5,[0,1,2],e)

    e=[(0,3,3,2),(3,4,0,1),(4,3,0,1),(5,6,0,1),(6,5,0,1),
       (3,5,1,1),(6,4,1,1),(3,2,2,5),(6,1,4,3)]
    r=directed_leading_response(7,[0,1,2],e)
    assert len(r.aggregation)==3
    assert r.terms[(0,1)]==(5,F(6,5))
    assert r.terms==brute_directed(7,[0,1,2],e)

    # Distinct row scales and a 3-cycle, not a symmetric electrical quotient.
    e=[(0,3,1,1),(3,4,-2,2),(4,5,0,1),(5,3,1,3),
       (4,1,2,5),(5,2,2,7)]
    r=directed_leading_response(6,[0,1,2],e)
    assert r.terms[(0,1)]==(2,F(15,7))
    assert r.terms==brute_directed(6,[0,1,2],e)

    for N in (10,100,1000):
        t=F(1,N)
        pi,p0,rows=reflecting_exit([[0,1-t],[1-t**9,0]],[[t,0],[0,t**9]])
        assert pi[0]>pi[1]>0
        assert rows[0][1]==(1-t)*t**9/(t+t**9-t**10)
        assert rows[1][1]==t**9/(t+t**9-t**10)
        rel=abs(rows[1][1]/p0[1]-1)
        assert t/2<rel<2*t
        assert all(abs(x/y-1)<2*t for row in rows for x,y in zip(row,p0))

    rng=Random(743)
    for _ in range(135):
        n=rng.randint(3,7)
        B=tuple(sorted(rng.sample(range(n),rng.randint(1,n))))
        m=min(B)
        edges={(i,m) for i in range(n) if i not in B}
        if rng.randrange(2):
            edges.update((i,i+1) for i in range(n-1))
            edges.update((i+1,i) for i in range(n-1) if rng.randrange(2))
        avail=[(i,j) for i in range(n) for j in range(n) if i!=j]
        edges.update(rng.sample(avail,rng.randint(0,min(12,len(avail)))))
        e=[(i,j,F(rng.randint(-5,10),rng.randint(1,4)),F(rng.randint(1,7),rng.randint(1,4)))
           for i,j in sorted(edges)]
        if rng.randrange(2):
            u,v=rng.choice(avail)
            e.append((u,v,0,F(3,8)))
        got=directed_leading_response(n,B,e).terms
        assert got==directed_star_mesh(n,B,e)==brute_directed(n,B,e)

if __name__=="__main__":
    run()
    print("#743 / A266: non-reciprocal trap, three-level contraction, distinct")
    print("row scales, rare exit relative test, and 135 exact forest/star crosschecks passed.")

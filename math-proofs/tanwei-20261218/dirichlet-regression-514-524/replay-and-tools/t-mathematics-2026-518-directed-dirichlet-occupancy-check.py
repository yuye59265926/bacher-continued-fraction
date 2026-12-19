#!/usr/bin/env python3
"""Replay balanced directed ensembles, leakage budgets and occupancy lifts."""
from fractions import Fraction as F
from collections import defaultdict
from itertools import permutations
from contextlib import redirect_stdout
from os.path import dirname, join
import io, json, random, runpy, sys
from directed_dirichlet_mixture import analyze


def protocol(N,E,B,W,**kw):
    return dict(n=N,arcs=E,boundary={str(v):p for v,p in B.items()},
                weights=[list(map(str,w)) for w in W],**kw)


def circuit(A,W,cycle,c):
    for u,v in zip(cycle,cycle[1:]+cycle[:1]):
        W[A[u,v]]+=c


def value(out):
    return tuple(tuple(map(F,p)) for p in out["positions"])


def main():
    rng=random.Random(1834518)
    for seed in range(40):
        n=rng.randrange(4,8);A=list(permutations(range(n),2))
        index={a:i for i,a in enumerate(A)}
        p=[F(rng.randrange(1,6),rng.randrange(1,4)) for _ in range(n)]
        B={0:[1,0],1:[0,1]}
        rows=[]
        leak=[]
        for i in range(3):
            W=[F(0)]*len(A)
            circuit(index,W,list(range(n)),F(1))
            for _ in range(5):
                k=rng.randrange(2,n+1)
                circuit(index,W,rng.sample(list(range(n)),k),F(rng.randrange(1,5)))
            rows.append([w/p[u] for w,(u,v) in zip(W,A)])
            if seed%2:
                v=rng.randrange(2,n)
                W[index[v,0]]+=F(i+1)
            else:
                v=n-1
                before=sum(W[index[v,b]] for b in B)
                assert before
                W[index[0,v]]+=F(2,3)*before
            leak.append([w/p[u] for w,(u,v) in zip(W,A)])
        O=analyze(protocol(n,A,B,rows,node_scale=list(map(str,p)),mix=[1,2,3]))
        assert O["imbalance_budget"]=="0"
        Q=analyze(protocol(n,A,B,leak,node_scale=list(map(str,p)),mix=[1,2,3]))
        assert 0<F(Q["imbalance_budget"])<=1
        err=F(Q["observed_distance"])
        assert err<=F(Q["uniform_bound"])
        for r in Q["node_certificates"].values():
            assert sum(map(F,r["cut_terms"]))==F(r["green_arc_variation"])
    print("40 common-balance ensembles, 40 exit-paid perturbations")

    for j in range(1,8):
        t=F(1,10**j)
        A=[(2,3),(3,2),(2,0),(0,2),(3,1),(1,3)]
        W=[[1,1,t,t,t,t],[2,1,4*t,4*t,2*t,2*t]]
        spec=protocol(4,A,{0:[0],1:[1]},W,reference=[[0],[1],["1/2"],["1/2"]])
        raw=analyze(spec)
        assert value(raw)[2:]==((9/(19+15*t),),((9+15*t)/(19+15*t),))
        assert F(raw["reference_sample_radius"])<=t/2
        assert F(raw["observed_distance"])>=F(1,38)
        assert F(raw["imbalance_budget"])==1/(2*t)
        normed=analyze(dict(spec,mode="occupancy"))
        assert F(normed["observed_distance"])<=2*t
        assert normed["imbalance_budget"]=="0"
    print("7 reversible-tree failure/amplification scales, with occupancy rescue")

    control=protocol(4,[(2,3),(3,2),(3,1)],{0:[0],1:[1]},[[1,2,1],[2,1,1]])
    assert analyze(control)["imbalance_budget"] is None
    assert analyze(dict(control,mode="occupancy"))["imbalance_budget"]=="0"

    for j in range(65):
        n=rng.randrange(4,9)
        E=[(u,v) for u in range(2,n) for v in range(n)
           if u!=v and (v==u-1 or rng.randrange(3)==0)]
        W=[[F(rng.randrange(1,7) if v==u-1 else rng.randrange(7),rng.randrange(1,4))
            for u,v in E] for _ in range(2+j%3)]
        spec=protocol(n,E,{0:[0,-1],1:[1,1]},W,mode="occupancy")
        O=analyze(spec)
        assert O["imbalance_budget"]=="0" and len(O["ghost_arcs"])==n-2
        assert all(F(a)>0 for S in O["occupancy_scales"] for a in S.values())
        # Each normalized output row is in the convex hull of the sample rows:
        # reconstruct it independently from sample scales and row masses.
        Wmix=[F(w) for w in O["mixture_rates"][:len(E)]]
        N=O["occupancy_scales"]
        for u in range(2,n):
            J=[e for e,(a,b) in enumerate(E) if a==u]
            totals=[sum(w[e] for e in J) for w in W]
            action=[F(l[str(u)])*t for l,t in zip(N,totals)]
            A=sum(action)
            T=sum(Wmix[e] for e in J)
            assert all(Wmix[e]/T==sum(a*w[e]/d for a,w,d in zip(action,W,totals))/A for e in J)
    print("65 canonical-policy blends and one no-finite-budget control")

    for spec in (
        protocol(3,[(2,1)],{0:[0],1:[1]},[[0]]),
        protocol(3,[(2,1)],{0:[0],1:[1]},[[-1]]),
        protocol(3,[(2,1)],{0:[0],1:[1]},[[1]],node_scale=[1,1,0]),
        protocol(3,[(2,1)],{0:[0],1:[1]},[[1]],reference=[[0],[2],[0]])):
        try:
            analyze(spec)
        except ValueError:
            pass
        else:
            raise AssertionError("invalid network accepted")
    old=sys.argv[:];out=io.StringIO()
    try:
        sys.argv=["directed_dirichlet_mixture.py","--example"]
        with redirect_stdout(out):
            runpy.run_path(join(dirname(__file__),"directed_dirichlet_mixture.py"),run_name="__main__")
    finally:
        sys.argv=old
    assert analyze(json.loads(out.getvalue()))["imbalance_budget"]=="0"
    print("4 input rejects and CLI passed")


if __name__=="__main__":
    main()

#!/usr/bin/env python3
"""Replay exact level certificates, brute orders and rank compression."""
from collections import defaultdict
from contextlib import redirect_stdout
from fractions import Fraction as F
from itertools import combinations, product
from os.path import dirname, join as pathjoin
import io, json, random, runpy, sys
from dirichlet_level_separator import analyze, reduce_table, cutrow


def adj_data(spec):
    E=spec["edges"]
    A=[[] for _ in range(spec["n"])]
    for u,v in E:
        A[u].append(v);A[v].append(u)
    return A


def verify(spec,ans):
    assert ans["feasible"]
    W=list(map(F,ans["weights"]))
    h=list(map(F,ans["potentials"]))
    lo,hi=spec["low"],spec["high"]
    n=spec["n"]
    assert len(h)==n and h[lo]==0 and h[hi]==1
    assert len({h[v] for v in spec["marked"]})<=1
    assert len(W)==len(spec["edges"]) and min(W)>=1 and max(W)<=len(W)*(n-1)
    a=[F(0)]*n
    for (u,v),w in zip(spec["edges"],W):
        a[u]+=w*(h[u]-h[v]);a[v]-=w*(h[u]-h[v])
    assert not any(q for v,q in enumerate(a) if v not in (lo,hi))


def brute_order(spec):
    A=adj_data(spec)
    n=spec["n"]
    lo,hi=spec["low"],spec["high"]
    I=[v for v in range(n) if v not in (lo,hi)]
    x=[0]*n
    x[hi]=n-1
    for t in product(range(n),repeat=n-2):
        for v,g in zip(I,t):
            x[v]=g
        if len({x[v] for v in spec["marked"]})>1:
            continue
        good=True
        for v in I:
            a=min(x[z] for z in A[v]);b=max(x[z] for z in A[v])
            if not (a==x[v]==b or a<x[v]<b):
                good=False;break
        if good:
            return True
    return False


def direct_reach(A,terminal,allowed):
    C={terminal}
    while True:
        CC=C|{v for u in C for v in A[u] if v in allowed}
        if C==CC:
            return C
        C=CC


def brute_labels(spec):
    A=adj_data(spec)
    n=spec["n"]
    lo,hi=spec["low"],spec["high"]
    M=set(spec["marked"])
    V=set(range(n))
    if M.isdisjoint(direct_reach(A,hi,V-{lo})):
        return True
    if M.isdisjoint(direct_reach(A,lo,V-{hi})):
        return True
    if {lo,hi}&M:
        return False
    side={lo:0,hi:2,**{k:1 for k in M}}
    free=sorted(V-set(side))
    for labels in product(range(3),repeat=len(free)):
        x={**side,**dict(zip(free,labels))}
        if any(bool({v for v in A[u] if x[v]==0})!=bool({v for v in A[u] if x[v]==2})
               for u in V if x[u]==1):
            continue
        C={u for u in V if x[u]==0}
        D={u for u in V if x[u]==2}
        if direct_reach(A,lo,C)==C and direct_reach(A,hi,D)==D:
            return True
    return False


def partitions(n):
    A=[(0,)]
    for _ in range(n-1):
        A=[t+(j,) for t in A for j in range(max(t)+2)]
    return A


def pairs_connect(p,q):
    n=len(p)
    adj=[[] for _ in p]
    for i,j in combinations(range(n),2):
        if p[i]==p[j] or q[i]==q[j]:
            adj[i].append(j);adj[j].append(i)
    return len(direct_reach(adj,0,set(range(n))))==n


def main():
    rng=random.Random(1714514)
    examples=[
      (6,[(0,2),(2,1),(0,3),(3,1),(2,4),(3,5)],[2,3,4,5],True,"marked-separator"),
      (4,[(0,2),(2,3),(3,1)],[2,3],False,None),
      (5,[(0,2),(2,1),(0,3),(3,4)],[0,3,4],True,"boundary-low"),
      (5,[(0,2),(2,1),(1,3),(3,4)],[1,3,4],True,"boundary-high"),
      (5,[(0,2),(2,3),(3,1),(2,4)],[2,4],True,"marked-separator"),
      (5,[(0,2),(2,1),(0,3),(1,4)],[2,3,4],False,None)]
    for n,E,M,expected,mode in examples:
        s=dict(n=n,edges=E,low=0,high=1,marked=M)
        a=analyze(s)
        assert a["feasible"]==expected
        if expected:
            assert a["mode"]==mode
            verify(s,a)
    print("named examples:",len(examples))

    yes=no=compared=skipped=0
    for j in range(114):
        n=rng.randrange(3,10)
        E={(v,rng.randrange(v)) for v in range(1,n)}
        E={tuple(sorted(e)) for e in E}
        for v,w in combinations(range(n),2):
            if rng.randrange(7)<(j%4):
                E.add((v,w))
        E=sorted(E)
        lo,hi=rng.sample(range(n),2)
        # Most cases use a genuine potential comparison rather than endpoints.
        P=[v for v in range(n) if j%8==0 or v not in (lo,hi)]
        marked=rng.sample(P,rng.randrange(1,len(P)+1))
        o=list(range(n));rng.shuffle(o)
        s=dict(n=n,edges=E,low=lo,high=hi,marked=marked,order=o)
        a=analyze(s)
        b=brute_labels(s)
        assert a["feasible"]==b
        if n<=6:
            assert a["feasible"]==brute_order(s)
            compared+=1
        if j<48:
            assert analyze(dict(s,compress=False))["feasible"]==b
        if a["feasible"]:
            verify(s,a);yes+=1
        else:
            no+=1
        skipped+=a.get("stats",{}).get("rank_discarded",0)
    print("random exact:",yes,no,"full weak-order checks:",compared,"pruned rows:",skipped)

    n=6
    P=partitions(n)
    label=(0,2,0,0,2,2)
    flags=(0,)*n
    cuts=0
    for _ in range(17):
        sample=rng.sample(P,70)
        T={(label,flags,p):k for k,p in enumerate(sample)}
        R=reduce_table(T)
        assert len(R)<=2**(n-1)
        assert len(R)<len(T)
        chosen=[p for _,_,p in R]
        for q in P:
            z=any(pairs_connect(p,q) for p in sample)
            assert z==any(pairs_connect(p,q) for p in chosen)
            if cuts%41==0:
                cp=cutrow(q)
                assert all(pairs_connect(p,q)==bool((cp&cutrow(p)).bit_count()%2)
                           for p in sample)
            cuts+=1
    print("arbitrary suffix partition checks:",cuts)

    # A real join discards a dependent cut-incidence row.
    E=[(5,2),(5,3),(5,0),(6,3),(6,4),(6,0),(7,2),(7,4),(7,0),
       (2,1),(3,1),(4,1),(0,8),(1,8),(0,9),(1,9)]
    raw=dict(n=10,edges=E,low=0,high=1,marked=[8,9],
             order=[5,6,7,2,3,4,8,9,0,1])
    a=analyze(raw)
    assert a["stats"]["rank_discarded"]>0
    assert a["feasible"]==analyze(dict(raw,compress=False))["feasible"]
    verify(raw,a)
    print("real joined network pruned rows:",a["stats"]["rank_discarded"])

    # Wide observed set with one unmarked bypass to force the width DP.
    n=75
    E=[(u,v) for v in range(2,n) for u in (0,1)]
    raw=dict(n=n,edges=E,low=0,high=1,marked=list(range(2,n-1)))
    a=analyze(raw)
    assert a["feasible"] and a["stats"]["width"]==2
    verify(raw,a)
    print("72 marked vertices on a width-two parallel network")

    # A positive certificate on width two need not lie in any fixed ratio box.
    for m in (2,3,5,12,20):
        n=2
        paths=[]
        for _ in range(2):
            paths.append([0]+list(range(n,n+m))+[1]);n+=m
        E=[tuple(e) for P in paths for e in zip(P,P[1:])]
        s=dict(n=n,edges=E,low=0,high=1,marked=[paths[0][1],paths[1][-2]])
        a=analyze(s)
        verify(s,a)
        assert a["mode"]=="marked-separator"
        h=[F(0)]*n;h[1]=1
        resistances=[]
        for i,P in enumerate(paths):
            R=([m]+[1]*m) if i==0 else ([1]*m+[m])
            for u,v,r in zip(P,P[1:],R):
                h[v]=h[u]+F(r,sum(R))
            resistances+=R
        # The currently normalized witness weights can be scaled by m.
        a={"feasible":True,"potentials":list(map(str,h)),
           "weights":[str(F(m,r)) for r in resistances]}
        verify(s,a)
        assert max(resistances)/min(resistances)==m
        for k in range(1,m):
            assert F(k,k+m)<F(m,k+m)
    print("five cycles with exact minimum conductance ratio m")

    for bad in (
        dict(n=3,edges=[(0,1)],low=0,high=1,marked=[]),
        dict(n=2,edges=[(0,1),(1,0)],low=0,high=1,marked=[]),
        dict(n=2,edges=[(0,1)],low=0,high=1,marked=[2]),
        dict(n=2,edges=[(0,1)],low=0,high=1,marked=[],order=[1])):
        try:
            analyze(bad)
        except ValueError:
            pass
        else:
            raise AssertionError("invalid input was accepted")
    before=sys.argv[:]
    out=io.StringIO()
    try:
        sys.argv=["dirichlet_level_separator.py","--example"]
        with redirect_stdout(out):
            runpy.run_path(pathjoin(dirname(__file__),"dirichlet_level_separator.py"),run_name="__main__")
    finally:
        sys.argv=before
    s=json.loads(out.getvalue())
    verify(s,analyze(s))
    print("4 invalid inputs and CLI passed")


if __name__=="__main__":
    main()

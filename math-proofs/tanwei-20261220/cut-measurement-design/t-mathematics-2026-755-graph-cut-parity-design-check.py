"""Author replay #755. Adjacent A278 t-tool-2026-graph-cut-parity-design.py."""
from collections import Counter
from fractions import Fraction as F
from importlib.util import module_from_spec, spec_from_file_location
from itertools import combinations, product
from math import comb
from pathlib import Path
from random import Random
from sys import modules

if "a278" in modules:
    T=modules["a278"]
else:
    spec=spec_from_file_location("a278",Path(__file__).with_name("t-tool-2026-graph-cut-parity-design.py"))
    T=module_from_spec(spec)
    modules["a278"]=T
    spec.loader.exec_module(T)


def variance_oracle(l,t):
    m=l+t
    intervals=[]
    for r in set((m//2,(m+1)//2)):
        mu=F(l*r,m)
        nu=F(l*t*r*(m-r),m*m*(m-1))
        js=[j for j in range(0,l+1,2) if 0<=r-j<=t]
        z=[(b-mu)*(mu-a)-nu for a in js for b in js if a<=mu<=b]
        if z:
            intervals.extend(z)
    return bool(intervals) and min(intervals)<=0<=max(intervals)


def cycle_graph(l,t):
    # One pendant path, all its edges are bridges. n=m for connected example.
    return tuple((j,(j+1)%l) for j in range(l))+tuple((j-1,j) for j in range(l,l+t))


def all_distinct_cuts(n,E):
    return {frozenset(j for j,(u,v) in enumerate(E) if (S>>u^S>>v)&1)
            for S in range(1<<(n-1))}


def direct(n,edges):
    d=T.model(n,edges)
    W=d.unicycle_types()
    assert W is not None and d.verify(W)
    groups=[set(X) for X in d.classes]
    allcuts=all_distinct_cuts(n,edges)
    cnt=Counter(tuple(len(S&G) for G in groups) for S in allcuts)
    for u,p in W:
        k=1
        for G,j in zip(groups,u):
            k*=comb(len(G),j)
        assert cnt[u]==k
    want=dict(W)
    meas=[(E,want[u]/cnt[u]) for E in allcuts
          if (u:=tuple(len(E&G) for G in groups)) in want]
    m=len(edges)
    assert sum(p for E,p in meas)==1
    mean1=sum(F(sum(u),m)*p for u,p in W)
    mean2=mean1-T.ambient(m)
    for i in range(m):
        for j in range(i,m):
            q=sum(p for E,p in meas if {i,j}<=E)
            assert q==(mean1 if i==j else mean2)
    rng=Random(17)
    for i in range(20):
        S=set(d.sample(W,rng))
        D={j for j,(x,y) in enumerate(edges) if (x in S)!=(y in S)}
        assert len(D) in (m//2,(m+1)//2)
    particular=tuple(d.central_types())
    assert all(d.legal(u) for u in particular)
    assert all(u in particular for u,p in W)
    return len(meas)


def counter():
    d=T.model(6,[(0,1),(1,2),(2,0),(3,4),(4,5),(5,3),(2,3)])
    assert d.rank==2 and d.sizes==(1,3,3)
    J=tuple(d.central_types())
    # Any optimum would be on r=4 (triangle certificate), with the bridge
    # cut a positive fraction. The actual central types contradict this.
    assert all(u[0]==0 for u in J if sum(u)==4)
    assert T.unicyclic(3,4) is not None
    assert T.unicyclic(3,5) is None
    assert T.unicyclic(6,2) is None
    assert T.unicyclic(4,4) is not None
    brute=all_distinct_cuts(d.n,d.edges)
    for mask in range(1<<len(d.edges)):
        D=frozenset(i for i in range(len(d.edges)) if mask>>i&1)
        admissible=d.legal(tuple(len(D&set(C)) for C in d.classes))
        assert admissible==(D in brute)
        if admissible:
            S=set(d.side_of(D))
            assert D=={i for i,(x,y) in enumerate(d.edges) if (x in S)!=(y in S)}
    return J


if __name__=="__main__":
    ct=0
    for l in range(3,65):
        for t in range(72):
            z=variance_oracle(l,t)
            assert z==T.unicyclic_table(l,t)==(T.unicyclic(l,t) is not None)
            ct+=1
    print("PASS exact arbitrary-mixture variance vs single-shell and table:",ct)
    fam=((3,4),(3,6),(4,0),(4,3),(4,4),(5,0),(5,4),(6,10),(7,4))
    # Direct enumeration is for small graphs; the larger C6+t10 boundary
    # is still certified without listing its vertex cuts.
    run=[(l,t,direct(l+t,cycle_graph(l,t))) for l,t in fam if l+t<=11]
    d=T.model(16,cycle_graph(6,10))
    assert d.verify(d.unicycle_types())
    assert max(F(j*(6-j),6*5) for j in (0,2,4,6))==F(4,15)<T.ambient(6)
    print("PASS physical Gram and sampling:",run)
    print("PASS all two-cycle masks and the non-composable constraint:",counter())

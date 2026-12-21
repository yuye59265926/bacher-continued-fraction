"""Author replay #747 / A270, with the original A269 module alongside."""
from fractions import Fraction as F
import importlib.util
from itertools import combinations
from pathlib import Path
from random import Random
import sys

def load(name,file):
    if name in sys.modules:
        return sys.modules[name]
    spec=importlib.util.spec_from_file_location(name,Path(__file__).with_name(file))
    m=importlib.util.module_from_spec(spec)
    sys.modules[name]=m
    spec.loader.exec_module(m)
    return m

a=load("short_spectral_certificate","t-tool-2026-short-spectral-certificate.py")
b=load("pendant_spectral_envelope","t-tool-2026-pendant-spectral-envelope.py")


def counts(n,E,B,G,t):
    A=a.response(n,E,B)
    C=a.short_response(n,E,B,G)
    # Full symmetric inertia: common-component kernel does not affect negatives.
    return a.inertia([[t*x-y for x,y in zip(r,s)] for r,s in zip(A,C)])[2]


def one_slots_at(p,w):
    assert p.dimension==1
    assert p.original_current[0][0]/p.shorted_current[0][0]==w
    lo,hi=p.bracket(1,28)
    assert lo<=w<=hi and hi-lo<F(1,10**6)


def run():
    G=[(2,3)]
    E=[(0,1,1),(1,2,4),(2,3,1),(3,4,4),(4,5,1)]
    x=b.from_network(6,E,[0,5],[2,3],G)
    y=b.from_network(6,E,[0,5],[1,2,3,4],G)
    one_slots_at(x,F(3))
    one_slots_at(y,F(7,5))
    assert counts(6,E,[0,5],G,F(7,5))==0

    G=((0,1),(2,3))
    I=[(0,1,1),(2,3,1)]
    for h in (1,2,5):
        p=b.port_pencils(4,I+[(1,2,h)],[4,0,0,4],G)
        one_slots_at(p,1+F(2)/(F(1,2)+F(1,h)))
        p=b.port_pencils(4,I+[(i,j,h) for i in (0,1) for j in (2,3)],[1]*4,G)
        top=1+F(1,2+2*h)
        assert p.count_above(top)==0
        assert p.count_above(top-F(1,100))==2
        assert p.count_above(1)==2

    rng=Random(747)
    thresholds=[F(1),F(11,10),F(3,2),F(2),F(3),F(5)]
    for _ in range(65):
        n=rng.randint(6,9)
        pairs=set((i,i+1) for i in range(n-1))
        avail=list(combinations(range(n),2))
        pairs.update(rng.sample(avail,rng.randrange(min(14,len(avail))+1)))
        E=[(i,j,F(rng.randint(1,9),rng.randint(1,6))) for i,j in sorted(pairs)]
        B=(0,n-1)
        G=((1,2),(3,4))
        smaller=b.from_network(n,E,B,[1,2,3,4],G)
        larger=b.from_network(n,E,B,range(1,n-1),G)
        for t in thresholds:
            assert counts(n,E,B,G,t)<=larger.count_above(t)<=smaller.count_above(t)

    for _ in range(55):
        n=rng.randint(4,7)
        e=[(i,i+1,F(rng.randint(1,5),rng.randint(1,4))) for i in range(n-1)]
        e += [(0,n-1,1)]
        C=((0,1),(2,3))
        small=[F(rng.randrange(0,6),5) for k in range(n)]
        if not any(small):
            small[-1]=1
        large=[v+F(rng.randint(0,5),4) for v in small]
        x=b.port_pencils(n,e,small,C)
        y=b.port_pencils(n,e,large,C)
        z=b.port_pencils(n,e+[(0,1,1),(2,3,2)],small,C)
        ns,es,B,G=b.pendant_network(n,e,small,C)
        for t in thresholds:
            assert counts(ns,es,B,G,t)==x.count_above(t)
            assert z.count_above(t)<=x.count_above(t)<=y.count_above(t)

if __name__=="__main__":
    run()
    print("#747 / A270: exact sharp exterior spectrum, ordered knowledge refinement,")
    print("120 rational controls and both directions of cross-edge sensitivity passed.")

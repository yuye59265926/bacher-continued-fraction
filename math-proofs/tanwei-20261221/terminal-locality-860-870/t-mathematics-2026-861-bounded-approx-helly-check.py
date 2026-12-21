"""Cold replay for #861; only A384 in the same directory."""
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from random import Random
from runpy import run_path

a=run_path(str(Path(__file__).with_name("t-tool-2026-bounded-honeycomb-approx-helly.py")))
rng=Random(861)

def data(n,m,distinct):
    D=a["build"](n,m,distinct)
    Y=D["target"]
    assert a["global_lower"](D)>1+D["t"]/3
    assert max(a["sq"](a["sub"](u,v)) for u,v in combinations(Y.values(),2))<=36
    if distinct: assert len(set(Y.values()))==len(Y)
    for i,j in combinations(Y,2):
        l=abs(j-i)+int(0<=i<n)+int(0<=j<n)
        assert a["sq"](a["sub"](Y[i],Y[j]))<l*l
    return D

cnt=0
for n,m in ((3,2),(4,3),(5,3),(6,4),(7,5)):
    for diff in (False,True):
        D=data(n,m,diff)
        for k in range(m+1):
            for pin in combinations(D["target"],k):
                X,Y=a["construct"](D,pin)
                assert a["verify"](D,pin,X,Y)
                cnt+=1
for n,m in ((30,4),(48,8),(101,3),(125,16),(300,12)):
    D=data(n,m,True)
    for _ in range(30):
        pin=rng.sample(tuple(D["target"]),rng.randrange(m+1))
        X,Y=a["construct"](D,pin)
        assert a["verify"](D,pin,X,Y)
        cnt+=1
    # Long runs next to one or both anchored ends, plus tiny distant islands.
    patterns=[tuple(range(-1,m-1)),tuple(range(n-m+1,n+1)),(-1,n,0),(0,n-1)]
    for pin in patterns:
        X,Y=a["construct"](D,pin)
        assert a["verify"](D,pin,X,Y)
        cnt+=1
print(f"PASS: {cnt} sparse true full-tree placements, distinct-target variants,"
      " pairwise caps, diameter <= 6, and strict full pin stress gaps.")

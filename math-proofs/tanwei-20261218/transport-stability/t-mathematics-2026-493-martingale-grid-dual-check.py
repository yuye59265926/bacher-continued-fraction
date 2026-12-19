#!/usr/bin/env python3
"""Author replay #493. Standard library; requires named certificate JSON."""
import copy
import json
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
from random import Random
from path_grid_dual import envelope, masses, verify


def brute_envelopes():
    rng=Random(493)
    count=0
    for n in range(1,25):
        for _ in range(72):
            f=[rng.randrange(-120,121) for i in range(n)]
            c=rng.randrange(1,13)
            assert envelope(f,c)==[min(v+c*(j-i)**2 for j,v in enumerate(f)) for i in range(n)]
            count+=1
    print(f"{count} exact convex-envelope vs full-enumeration matches")


def brute_path():
    k,M=3,4
    p=[[0,-4,7],[0,5,0]]
    spec={"grid":M,"steps":k,"denominator":5,"p":p,"kernel":[[4,[[1,1]]],[3,[[2,1]]]]}
    x=[F(2*i-M,M) for i in range(M+1)]
    te=lambda a:2*a*a-1
    def fun(z):
        i,j=z[0],z[-1]
        return (sum(k*(x[z[q+1]]-x[z[q]])**2 for q in range(k))
            -sum(F(p[min(q,k-q)][abs(z[q]-M//2)],5) for q in range(k+1))
            +F(4,5)*x[i]*x[j]-F(3,5)*te(x[i])*te(x[j]))
    exact=min(fun(z) for z in product(range(M+1),repeat=k+1))
    assert F(verify(spec)["pointwise_residual"])==exact
    print("625 full paths agree with exact DP, including odd endpoint flip")


def det(A):
    a=[list(map(F,r)) for r in A]
    out=F(1)
    for i in range(len(a)):
        k=next((j for j in range(i,len(a)) if a[j][i]),None)
        if k is None:return F(0)
        if k!=i:a[k],a[i]=a[i],a[k];out=-out
        out*=a[i][i]
        for j in range(i+1,len(a)):
            f=a[j][i]/a[i][i]
            for t in range(i,len(a)):a[j][t]-=f*a[i][t]
    return out


def cone_control():
    m=[[7 if i==j else 4 if (i-j)%5 in (1,4) else 0 for j in range(5)] for i in range(5)]
    for k in range(1,6):
        for ids in combinations(range(5),k):
            assert det([[m[i][j] for j in ids] for i in ids])>0
    assert sum(m[i][i] for i in range(5))<sum(m[i][j] for i in range(5) for j in range(5) if i!=j)
    assert F(1,8)<(F(3,2)-1)/3 # finite three-Bernoulli extension lower 1/6, not 1/8
    print("31 positive principal minors but C5 support rejects the iid mixture; finite histogram parity control")


def certs(path):
    spec=json.loads(Path(path).read_text())
    report=verify(spec)
    val=F(report["per_edge_lower"])
    assert val==F(2043463415829,12500000000000)
    assert val>F(".16347707")
    assert F(report["snapping_energy_upper"])<F(".000572")
    for M in (4,12,24,64,spec["refine"]):
        rho=masses(M)
        assert sum(a for a,b in rho)<=1<=sum(b for a,b in rho)
        for (a,b),(c,d) in zip(rho,rho[::-1]):
            assert 0<=a<=d and 0<=c<=b
    bad=copy.deepcopy(spec)
    bad["kernel"][0][0]=-1
    try:verify(bad)
    except ValueError:pass
    else:raise AssertionError("negative kernel coefficient accepted")
    print(f"8-cut 385-state certified lower {float(val):.14f}; valid symmetric mass intervals and negative-kernel rejection")


if __name__=="__main__":
    import sys
    brute_envelopes()
    brute_path()
    cone_control()
    certs(sys.argv[1] if len(sys.argv)>1 else Path(__file__).with_name("exchangeable_grid_dual_k8.json"))

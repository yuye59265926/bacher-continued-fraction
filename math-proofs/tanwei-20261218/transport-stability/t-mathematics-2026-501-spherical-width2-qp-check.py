#!/usr/bin/env python3
"""Author replay #501; exact QP KKT, rank-two interval DP and controls."""
from copy import deepcopy
from fractions import Fraction as F
from itertools import product
from random import Random
from spherical_width2_qp import compatible,distance,layout,planar,three_bundles,triangle,verify


def certificates():
    a=verify(triangle())
    b=verify(three_bundles())
    assert a["angular_pi2_coefficient"]=="1/3" and a["rank_two_optimal"]
    assert b["angular_pi2_coefficient"]=="3/2" and not b["rank_two_optimal"]
    # Full displayed fill Gram is rank three, but physical pins have rank two.
    fill={"parents":[[],[0],[0,1]],
          "edges":[[0,1,s,1] for s in (1,-1)]+[[1,2,s,1] for s in (1,-1)],
          "angles":{k:"1/2" for k in ("0,1","1,2","0,2")},"multipliers":{}}
    f=verify(fill)
    assert f["angular_pi2_coefficient"]=="1" and f["rank_two_optimal"]
    p=list(map(F,f["rank_two_phases_pi_units"]))
    assert distance(p[0],p[2]) in (0,1)
    bad=deepcopy(three_bundles())
    bad["multipliers"]["tri:0,1,3:0,1"]=0
    bad1=deepcopy(triangle());bad1["angles"]["0,1"]="3/4"
    bad2=deepcopy(fill);bad2["parents"]+=[[0,1,2]]
    bad3=deepcopy(fill);bad3["multipliers"]={"lo:0,1":1}
    for bad in (bad,bad1,bad2,bad3):
        try:verify(bad)
        except ValueError:pass
        else:raise AssertionError("bad certificate accepted")
    print("triangle, signed simple bundle obstruction, and fill-only rank reduction verified; four bad certs rejected")


def local_intervals():
    n=6
    allints=[(F(i,n),F(j,n)) for i in range(n+1) for j in range(i,n+1)]
    count=0
    for U,V in product(allints,repeat=2):
        D=compatible([U],[V])
        actual=set()
        for i,j in product(range(n+1),repeat=2):
            x,y=F(i,n),F(j,n)
            if U[0]<=x<=U[1] and V[0]<=y<=V[1]:
                actual.add(abs(x-y));actual.add(min(x+y,2-x-y))
        assert actual=={F(k,n) for k in range(n+1) if any(l<=F(k,n)<=r for l,r in D)}
        count+=1
    print(f"{count} complete local interval checks")


def global_dp():
    rng=Random(501);n=5;m=3
    phases=[(F(0),)+tuple(F(i,m) for i in z) for z in product(range(2*m),repeat=n-1)]
    for trial in range(180):
        p=[]
        El=[]
        for w in range(n):
            parents=rng.choice([()]+[(u,) for u in range(w)]+El)
            p.append(parents)
            El.extend((u,w) for u in parents)
        parents,E,_=layout(p)
        pins={e:F(rng.randrange(m+1),m) for e in sorted(E) if rng.randrange(4)}
        # All pinned edge distances are in this subgroup. If they are
        # realizable, anchor each physical component at 0 and it stays
        # in the same finite subgroup; unpinned fill edges are unrestricted.
        exists=any(all(distance(q[u],q[v])==x for (u,v),x in pins.items()) for q in phases)
        sol=planar(parents,E,pins)
        assert (sol is not None)==exists
    print("180 exact global phase-enumeration controls")


if __name__=="__main__":
    certificates()
    local_intervals()
    global_dp()

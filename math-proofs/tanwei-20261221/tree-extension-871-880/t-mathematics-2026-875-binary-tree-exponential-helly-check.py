"""Author cold replay #875; A398 and A395 are adjacent."""
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
import random,runpy
A=runpy.run_path(str(Path(__file__).with_name("t-tool-2026-weighted-binary-tree-helly.py")))
build,place,same,dot,sub,sgn=(A[k] for k in
    ("build","place","same_point","dot","minus","linear_radical_sign"))
rng=random.Random(808)
layouts=edges=0
for M in (1,2,4,8,16,32):
    d=build(M);V=d["V"];N=len(V);H=d["tree_height"];L=d["log_bound"];T=d["true_targets"]
    assert N==(1<<(H+1))-1 and (1<<H)>=2*M
    assert len({u[-1] for u in d["X"].values()})<=2  # simplex chart coordinate
    assert d["s"]-d["t"]/100>1+Q(1,3240000*L*L)
    for v,(a,b,m) in T.items():
        base,bb,mm,_=d["targets"][v]
        sd=sub(a,base)
        assert sum(a)==d["s"] and sum(b)==0 and 0<dot(sd,sd)<(d["t"]/100)**2
        assert b==bb and m==mm and dot(d["B"][v],b)==-d["s"]*m
    assert not any(same(T[u],T[v]) for u,v in combinations(V,2))
    Ss=[set(V[:M]),set(V[-M:])]
    if M<=2:
        Ss.extend(set(p) for i in range(M+1) for p in combinations(V,i))
        alpha,_=A["A"]["measure_cut_bound"](V,d["E"],d["mu"],M)
        assert alpha>=Q(1,6*L)
    Ss.extend(set(rng.sample(V,M)) for _ in range(5))
    Ss.extend(set(rng.sample(V,M//2)) for _ in range(3))
    for S in Ss:
        mass=sum(d["mu"][u] for u in S)
        outside=set.union(*(d["A"][u] for u in S))-S if S else set()
        assert sum(d["mu"][v] for v in outside)>=mass/(6*L)
        Y,Q0,E2=place(d,S)
        assert all(sum(p)==d["s"] for p in Y.values())
        for (u,v),b in E2.items():
            D=sub(Y[u],Y[v]);assert dot(D,D)==b<1
        for u in V:
            if u in S:
                assert Q0[u]==T[u]
                a,b,m=Q0[u];x=sub(Y[u],a)
                assert sgn(dot(x,x)+dot(b,b)/m-1,-2*dot(x,b),m)<0
            else:assert Q0[u]==Y[u]
        layouts+=1;edges+=len(E2)+len(Q0)
z=A["two_radicals_zero"]
assert z(0,1,2,-2,8) and not z(0,1,2,2,8)
assert z(1,1,4,-3,4) and not z(-1,1,4,-3,4)
assert A["same_point"](((0,),(1,),2),((0,),(2,),8))
print("%d exact layouts in affine dimension at most 3; %d actual unit-edge checks; 6 binary depths, distinct symbolic targets and radical controls."%(layouts,edges))

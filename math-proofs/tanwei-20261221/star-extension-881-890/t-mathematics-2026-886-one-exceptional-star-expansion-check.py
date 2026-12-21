"""Exact author replay for #886, standard library with sibling A409."""
from fractions import Fraction as Q
from pathlib import Path
from itertools import combinations
import runpy

T=runpy.run_path(str(Path(__file__).with_name("t-tool-2026-star-exceptional-arm.py")))


def actual_lower_trial(m,t,q):
    d=(1+t)**2;r=min(d,2*Q(m-1,m));u=d-r
    if q<r:return "no"
    a,b=T["sqrt_bounds"](q)
    c,z=T["sqrt_bounds"](q-r)
    x,y=T["sqrt_bounds"](u)
    if b*t+z<x:return "no"
    if a*t+c>=y:return "yes"
    return "uncertain"


def main():
    profiles=grams=violations=reciprocal=edges=0
    phase=set()
    for m in (2,3,4,7,10,31,128):
        for t in map(Q,("1/20","1/5","1/3","2/5","1/2","3/4","1","5/4","3/2","2","9")):
            p=T["profile"](m,t);a,b=p["factor_sq"];phase.add(p["phase"])
            D=Q(1,1<<40)
            assert actual_lower_trial(m,t,a-D)=="no"
            assert actual_lower_trial(m,t,b+D)=="yes"
            assert T["canonical_test"]((t,)+(1,)*m)["euclidean"]==p["leaf_canonical_is_euclidean"]
            lim=Q(2*m,m+1)
            assert a<=lim and (t!=1 or a<=lim<=b)
            if p["phase"]=="active":
                x,y=T["profile"](m,1/t)["factor_sq"]
                assert max(a,x)<=min(b,y)
                reciprocal+=1
            profiles+=1
    assert phase=={"active","clipped","plateau"}
    cases=[(Q(1,20),1,1,1), (Q(1,20),1,1,1,1,1), (Q(1,3),2,3),
           (1,2,3,4), (2,2,2,3,3), (1,1,1,1), (Q(1,9),2,2,2,4,4)]
    for raw in cases:
        R=tuple(map(Q,raw));n=len(R)
        G=T["centered_gram"](R);P=T["canonical_test"](R);q,slack=T["carrier_check"](R)
        assert q==Q(2*(n-1),n)
        assert all(sum(row)==0 for row in G)
        for i,j in combinations(range(n),2):
            D=G[i][i]+G[j][j]-2*G[i][j]
            assert D==(R[i]+R[j])**2
            assert q*(R[i]**2+R[j]**2+2*R[i]*R[j]/(n-1))-D==slack[i,j]
            edges+=1
        if not P["euclidean"]:
            z=P["zero_sum_witness"]
            v=sum(z[i]*z[j]*(R[i]+R[j])**2 for i in range(n) for j in range(n) if i!=j)
            assert sum(z)==0 and v==P["distance_quadratic"]>0
            assert sum(G[i][j]*z[i]*z[j] for i in range(n) for j in range(n))==-v/2
            violations+=1
        grams+=1
    assert violations>=2 and grams-violations>=2
    print("cold #886 sharp profiles",profiles,"active reciprocal checks",reciprocal,
          "centered Gram/carrier pairs",edges,"non-Euclidean witnesses",violations)


if __name__=="__main__":main()

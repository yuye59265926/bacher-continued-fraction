"""Cold replay #885. A408 plus A402 for regular-profile true-tree cross-checks."""
from fractions import Fraction as Q
from pathlib import Path
from itertools import product
import runpy
p=Path(__file__)
T=runpy.run_path(str(p.with_name("t-tool-2026-orthogonal-double-star.py")))
A=runpy.run_path(str(p.with_name("t-tool-2026-suffix-ball-tree-extension.py")))


def main():
    caps=irregular=grids=0;D=Q(1,10**10)
    for m,b in ((2,2),(2,3),(3,2),(3,3),(5,5),(10,3),(4,9),(8,11),(12,2),(2,18),(100,100)):
        (a,c),(t,u),(r,s)=T["sharp_cap"](m,b)
        x=(t+u)/2;G=[(x,b)]*m
        assert Q(1,2)<t<=u<1 and 1<a<=c<Q(8,3)
        assert T["trial"](G,a-D)["status"]=="no" and T["trial"](G,c+D)["status"]=="yes"
        assert A["tree_certificate"]([x,1-x],[b,m],a-D)[0]=="no"
        assert A["tree_certificate"]([x,1-x],[b,m],c+D)[0]=="yes"
        mixed=[(x,b)]*m;mixed[0]=(Q(1,4),b)
        less=[(x,b)]*m;less[0]=(x,b-1)
        assert T["trial"](mixed,a-D)["status"]=="yes"
        assert T["trial"](less,a-D)["status"]=="yes"
        caps+=1
    (l,u),(t,w),_=T["sharp_cap"](2,2);r,s=T["sqrt_bounds"](2,78)
    assert max(l,(5+4*r)/7)<=min(u,(5+4*s)/7)
    assert max(t,2*(r-1))<=min(w,2*(s-1))
    cases=[[(Q(1,3),2),(Q(3,4),2)],[(0,1),(Q(2,3),2),(Q(9,10),1)],
           [(Q(4,5),2)],[(Q(1,2),4),(Q(7,8),2),(Q(5,11),3),(0,1)],
           [(Q(3,4),2),(Q(6,7),3),(Q(1,6),5)],[(Q(3,10),8),(Q(1,7),9),(Q(2,3),4)]]
    for G in cases:
        a,c=T["bracket"](G,Q(1,1<<26))
        assert 1-Q(1,1<<26)<a<=c
        v=T["trial"](G,c+D)
        assert v["status"]=="yes" and sum(v["root_weights"])==1
        if a>D:assert T["trial"](G,a-D)["status"]=="no"
        irregular+=1
    for N in range(2,5):
        V=[Q(i+1,3) for i in range(1,N+1)]
        for p0 in (Q(-1,3),Q(1,4),Q(7,5)):
            C=[p0*Q(i-1,2) for i in range(N)]
            z,w,_=T["waterfill"](V,C)
            for a in product(range(9),repeat=N):
                if sum(a)!=8:continue
                f=sum(c*Q(x,8)-v*Q(x*x,64) for c,v,x in zip(C,V,a,strict=True))
                assert f<=z
                grids+=1
    print("cold #885 generically sharp caps",caps,"asymmetric root placements",irregular,
          "rational simplex checks",grids,"binary cap squared",float(l),"binary t",float(t))


if __name__=="__main__":main()

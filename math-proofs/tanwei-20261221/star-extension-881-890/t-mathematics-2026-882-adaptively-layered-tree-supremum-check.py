"""Author cold replay #882. A405 and A402 for finite-tree confirmation."""
from fractions import Fraction as Q
from pathlib import Path
import runpy

p=Path(__file__)
A=runpy.run_path(str(p.with_name("t-tool-2026-adaptive-layer-envelope.py")))
B=runpy.run_path(str(p.with_name("t-tool-2026-suffix-ball-tree-extension.py")))


def main():
    checked=finite=0
    for H in (1,2,3,4,5,7,8,15,16,32):
        for q in map(Q,[2,Q(5,2),Q(8,3),3,Q(25,8),Q(7,2),4,5,6,7,Q(31,4),8]):
            s,tr=A["trial"](H,q);u=A["mirror_trial"](H,q)
            if s!="uncertain" and u!="uncertain":
                assert s==u
                checked+=1
            for bounds,_,res in tr:
                assert 0<=bounds[0]<=bounds[1]<=1
    assert A["bracket"](1)==(2,2)
    assert A["trial"](2,Q(8,3))[0]=="yes"
    f=A["_raw"];c=Q(16,25)
    assert all(f(x,c)==y*y for x,y in ((Q(1),Q(3,5)),(Q(3,5),Q(2,5)),(Q(2,5),Q(0))))
    l,u=A["bracket"](3)
    assert l<=Q(25,8)<=u
    for H in (2,3,5,8,13,21):
        l,u=A["bracket"](H,Q(1,1<<22))
        q=l-Q(1,50)
        L=A["probe_lengths"](H,q,bits=53)
        assert len(L)==H and min(L)>0
        st,tr=B["tree_certificate"](L,4096,q,bits=90)
        assert st=="no"
        assert B["tree_certificate"](L,4096,u,bits=90)[0]=="yes"
        finite+=1
    vals=[];prev=Q(0)
    for n in (2,4,8,16):
        H=n**3;l,u=A["bracket"](H,Q(1,1<<20))
        scaled=(8-u)*n*n
        assert prev<scaled<27
        prev=scaled;vals.append((H,float(l),float(scaled)))
    assert prev>26
    print("cold #882 full/half cross-checks",checked,"finite b=4096 probes",finite,
          "horizons",vals,"finite exact squared thresholds",2,Q(8,3),Q(25,8))


if __name__=="__main__":main()

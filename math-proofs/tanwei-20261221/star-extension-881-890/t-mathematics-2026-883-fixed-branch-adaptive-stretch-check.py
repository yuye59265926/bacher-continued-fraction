"""Author cold replay #883. Requires A406 and generic tree solver A402."""
from fractions import Fraction as Q
from pathlib import Path
import runpy
p=Path(__file__)
T=runpy.run_path(str(p.with_name("t-tool-2026-fixed-branch-adaptive-control.py")))
U=runpy.run_path(str(p.with_name("t-tool-2026-suffix-ball-tree-extension.py")))


def main():
    windows=[];depths=0
    for b,d,M in ((2,Q(1,4),1),(5,Q(1,5),1),(3,Q(1,6),Q(3,2)),
                   (2,Q(1,20),Q(3,2)),(2,Q(1,50),Q(3,2)),
                   (3,Q(1,25),2),(5,Q(1,40),2),(2,Q(1,100),2)):
        z,k,q,h=T["synthesize"](b,d,M,maxdepth=12000,bits=65)
        assert z=="no" and k==len(h)
        assert T["verify"](b,q,h,bits=82)==("no",k)
        assert T["verify"](b,q,h[:-1],bits=81)==("yes",None)
        if d>=Q(1,6):
            L=T["lengths"](h)
            s,log=U["tree_certificate"](L,b,q,bits=80)
            assert s=="no" and len(log)==k
            assert U["tree_certificate"](L[:-1],b,q,bits=80)[0]=="yes"
        else:
            windows.append((b,str(d),k,round(float(d)**1.5*k,7)))
            depths+=k
    # The same short rational controls with different finite branching actually differ.
    q=Q(9,4);h=(1,Q(1,2))
    assert T["verify"](2,q,h)==("yes",None)
    assert T["verify"](12,q,h)==("no",2)
    # A further short survival test in the finite-b model.
    q=Q(200,27);h=(1,Q(1,60),Q(1,60),Q(1,60))
    assert T["verify"](2,q,h)[0]=="yes"
    # Preserve raw coefficient at b=2 despite terminal count growing as 2^H.
    assert T["zconst"](2)==Q(3,2) and T["zconst"](5)==Q(3,4)
    print("cold #883 literal A402 controls",3,"deep true prefixes",len(windows),
          "cumulative depths",depths,"branching contrast",1,"results",windows)


if __name__=="__main__":main()

"""Cold replay #880. A403 plus A402 for independent comparison on small trees."""
from fractions import Fraction as Q
from math import log
from pathlib import Path
import runpy
p=Path(__file__)
T=runpy.run_path(str(p.with_name("t-tool-2026-normalized-tree-bottleneck.py")))
U=runpy.run_path(str(p.with_name("t-tool-2026-suffix-ball-tree-extension.py")))


def main():
    const,br,trial=(T[k] for k in ("constants","bracket","trial"))
    small=trials=layers=0
    for b,rho,expected in ((2,Q(11,10),11),(2,Q(3,2),2),(3,Q(5,4),4),
                           (2,Q(2),1),(7,Q(5),1),(2,Q(1),1)):
        C=const(b,rho)
        st,end,k=trial(b,rho,50,C["cap_sq"])
        assert st=="yes" and end==50 and k==expected
        for H in (1,2,5,12):
            u,v=br(b,rho,H,Q(1,1<<25))
            x,y=U["bracket"]([rho**k for k in range(H)],b,Q(1,1<<25))
            assert max(u,x)<=min(v,y)
            small+=1
    examples=[]
    for b,rho,Hs in ((2,Q(1),(64,512,4096)),(3,Q(1),(32,512)),
                     (2,Q(11,10),(64,384,1200)),(2,Q(2),(32,256,1024)),
                     (2,Q(3),(32,256)),(7,Q(5),(16,256))):
        C=const(b,rho);B=C["cap_sq"]
        last=None
        for H in Hs:
            u,v=br(b,rho,H,Q(1,1<<20) if rho==1 else Q(1,1024*H*H))
            assert 1<=u<v<B and (last is None or last<u)
            last=v
            if rho!=1:
                l=(B-v)*H*H/C["gap_over_pi_sq"]
                z=(B-u)*H*H/C["gap_over_pi_sq"]
                assert l>0 and z<10
                if H>=1024:assert l>9
            scale=(log(H)**2 if rho==1 else H*H) # display only
            if H==Hs[-1]:
                examples.append((b,str(rho),H,float(B-v)*scale))
            trials+=1;layers+=H
    fixed=T["autonomous_failure"]
    hits=[]
    for d in (400,1600,6400,25600):
        a=fixed(Q(3,4),Q(2,3),Q(2,3),Q(1,d))
        b=fixed(Q(3,4),Q(2,3),Q(11,12),Q(1,d))
        assert a is not None and b is not None and 2*a<b<3*a
        hits.append((a,b))
    assert hits[-1]==(377,763)
    assert const(2,2)["gap_over_pi_sq"]==Q(32,7)
    print("cold #880 exact small cross-checks",small,"rooted profiles",trials,
          "total terminal depths in tested profiles",layers,"critical crosses",6,
          "half/full controls",hits)
    print("scaled gap lower endpoints; natural-log display rounded:",examples)


if __name__=="__main__":main()

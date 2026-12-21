"""Cold replay #810/A333; keep A333 standard-library tool next to checker."""
from fractions import Fraction as F
from pathlib import Path
from random import Random
from runpy import run_path

N=run_path(str(Path(__file__).with_name("t-tool-2026-noisy-convex-ramp-rounds.py")))
H,dist,scan,pairs,quant=(N[k] for k in
    ("Hinge","sup_distance","robust_rounds","lower_pairs","quantized_reply"))
W0=((F(0),F(0)),(F(1),F(-1,2)))
rng=Random(810)

def check_scan(f,e,R,mode):
    eta=e/100
    calls=[]
    def oracle(xs):
        assert all(0<=x<=1 for x in xs)
        j=len(calls)
        calls.append(xs)
        if mode==0:
            return tuple(quant(f,x,eta) for x in xs)
        return tuple(f(x)+eta*(1-2*((i+j+(x.numerator%3))%2)) for i,x in enumerate(xs))
    out=scan(oracle,f.left,f.right,e,R)
    assert len(calls)==len(out.rounds)<=R
    assert calls==[tuple(x for x,y in row) for row in out.rounds]
    assert dist(out.estimate,f)<=e
    q=[x for row in out.rounds for x,y in row]
    assert len(set(q))==len(q)
    assert dist(out.estimate,H(f.left,f.right,f.turn,F(0),F(0)))==out.estimate.height
    if out.estimate.height==0:
        return
    assert out.estimate.height<out.estimate.offset*f.turn
    assert out.estimate.height<(f.width_slope-out.estimate.offset)*(1-f.turn)
    TT=(f.turn,1-f.turn)
    slope=(f.offset,f.width_slope-f.offset)
    for d,side,y,j in out.selected:
        ell=f.height/slope[side]
        assert ell/8<=d<=F(3,4)*ell
        assert d==TT[side]/(1<<j)

def run():
    cases=0
    for p in (10,19,51,120,280):
        e=F(1,2**p)
        for t in (F(1,13),F(1,2),F(13,14)):
            for sh in (F(1,64),F(3,5),F(51,52),min(F(1,64),128*e),1-min(F(1,64),128*e)):
                a=F(rng.randrange(-5,5),3)
                W=F(rng.randrange(1,9),9)
                b=F(rng.randrange(-10,10),11)
                L,R=(a,b),(a+W,b-W*t)
                s=sh*W
                maxh=min(s*t,(W-s)*(1-t))
                for h in (F(0),min(maxh/2,e/3),min(maxh/2,8*e),maxh*F(7,8)):
                    f=H(L,R,t,h,s)
                    for r in (1,2,4,10):
                        check_scan(f,e,r,cases%2)
                        cases+=1
    paircases=0
    for p in (40,70,120,300):
        e=F(1,2**p);eta=e/100
        ps=pairs(e)
        assert len(ps)>0
        assert all(m[1]<n[0] for m,n in zip(ps,ps[1:]))
        candidates=[]
        for lo,hi,f,g in ps:
            assert dist(f,g)==4*e
            expected=(f.turn-hi,f.turn-lo)
            coords={x for x in f.sites()|g.sites() if not (expected[0]<x<expected[1])}
            coords|=set(expected)
            assert all(abs(f(x)-g(x))<=2*eta for x in coords)
            # Since these are all breakpoints outside the open window, this
            # verifies the entire continuous complement, not just sample hits.
            candidates.append(f)
            paircases+=1
        batch=(F(0),F(1),F(1,2),F(1,3),F(51,101))+tuple(
            F(1,2)-F(1,2**q)
            for q in (5,15,30,50,80,110,170))
        rows=tuple(tuple(quant(f,x,eta) for x in batch) for f in candidates)
        assert all(abs(quant(f,x,eta)-f(x))<=eta for f in candidates for x in batch)
        for j,x in enumerate(batch):
            arr=[z[j] for z in rows]
            assert arr==sorted(arr,reverse=x>F(1,2))
        assert len(set(rows))<=1+400*len(batch)
    print("PASS #810/A333:",cases,"fully sup-norm checked robust transcripts;",
          paircases,"continuous-complement pair windows; static quantization controls")
    A,B=W0; e=F(1,2**100)
    f=H(A,B,F(1,2),8*e,F(1,2**48))
    for r in (1,2,3,9):
        z=scan(lambda xs:tuple(quant(f,x,e/100) for x in xs),A,B,e,r)
        print("allowed",r,"actual",len(z.rounds),"q",sum(map(len,z.rounds)),
              "exact error/eps",dist(z.estimate,f)/e)

if __name__=="__main__":
    run()

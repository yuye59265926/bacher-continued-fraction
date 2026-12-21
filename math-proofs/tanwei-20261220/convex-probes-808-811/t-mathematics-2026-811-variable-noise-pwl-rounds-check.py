"""Cold replay #811/A334; keep A333 in the same directory."""
from fractions import Fraction as F
from pathlib import Path
from random import Random
from runpy import run_path

N=run_path(str(Path(__file__).with_name("t-tool-2026-variable-noise-pwl-rounds.py")))
H=N["Hinge"]; dist=N["B"]["sup_distance"]
rec,pack,sat=(N[k] for k in ("variable_rounds","sparse_width_pack","saturated_reply"))
rng=Random(811)

def check(f,e,eta,R):
    calls=[]
    def oracle(xs):
        calls.append(xs)
        q=len(calls)
        return tuple(f(x)+eta*F(((i+q+x.numerator)%3)-1) for i,x in enumerate(xs))
    ans=rec(oracle,f.left,f.right,e,eta,R)
    assert dist(f,ans.estimate)<=e
    assert len(calls)<=R
    assert calls==[tuple(x for x,y in w) for w in ans.rounds]
    allx=sum(calls,())
    assert len(set(allx))==len(allx)
    if eta<=e*e/(128*f.width_slope):
        assert len(allx)<=2 and len(calls)<=1
    h,s=ans.estimate.height,ans.estimate.offset
    if h:
        assert 0<s<f.width_slope
        assert h<s*f.turn
        assert h<(f.width_slope-s)*(1-f.turn)
    if ans.selected and ans.selected[0][3]>=0:
        ratio=max(2,e//(64*eta))
        true=(f.offset,f.width_slope-f.offset)
        for d,k,val,j in ans.selected:
            ell=f.height/true[k]
            assert ell/(4*ratio)<d<F(3,4)*ell
    return len(allx)

def run():
    checks,shortcut=0,0
    for p in (11,17,45,100,160):
        e=F(1,2**p)
        for t in (F(1,7),F(1,2),F(79,80)):
            W=rng.choice((F(1,3),F(1),F(8,3)))
            a=F(rng.randrange(-10,11),13)
            b=F(rng.randrange(-10,11),17)
            A,C=(a,b),(a+W,b-W*t)
            for s in (W/3,W*F(9,10),min(W/64,64*e),W-min(W/64,64*e)):
                maxh=min(s*t,(W-s)*(1-t))
                for h in (min(maxh/2,8*e),maxh*F(7,8)):
                    f=H(A,C,t,h,s)
                    for eta in (F(0),e*e/(128*W),e*e/(64*W),e/F(2**(p//2+9)),e/100):
                        for r in (1,2,4,12):
                            check(f,e,eta,r)
                            checks+=1
                            if eta<=e*e/(128*W):
                                shortcut+=1
    collisions=0
    for x in (F(0),F(1),F(1,2),F(1,2**200),1-F(1,2**200),F(13,23)):
        f,g=N["single_point_collision"](x)
        assert f(x)==g(x)
        assert dist(f,g)>=F(1,128)
        for z in (f,g):
            assert z.height<z.offset/2 and z.height<(1-z.offset)/2
        collisions+=1
    packcounts=0;symbols=0
    for p,q in ((40,7),(80,12),(160,27),(450,37),(600,90),(650,450),(1024,15)):
        e=F(1,2**p);eta=e/2**q
        fs=pack(e,eta)
        packcounts+=len(fs)
        for i,g in enumerate(fs):
            for f in fs[:i]:
                assert dist(f,g)>=4*e
        pts={F(0),F(1),F(1,2)}
        for f in fs:
            ell=f.height/f.offset
            assert ell<=F(1,4)
            assert f.height<(1-f.offset)/2
            pts.update((f.turn-ell/2, f.turn-ell, f.turn+f.height,
                        f.turn+2*f.height, f.turn-f.height/10))
        for x in pts:
            y=[sat(f,x,eta) for f in fs]
            assert y==sorted(y) and len(set(y))<=3
            assert all(abs(v-f(x))<=eta for f,v in zip(fs,y))
            if x>=F(1,2):
                assert len(set(y))<=1
            symbols+=1
    print("PASS #811/A334:",checks,"exact full sup checks including",shortcut,
          "ultralow noise cases;",collisions,"exact one-point collisions;",
          packcounts,"packed ramps;",symbols,"saturation symbol controls")
    e=F(1,2**120);A,C=(F(0),F(0)),(F(1),F(-1,2))
    f=H(A,C,F(1,2),8*e,F(1,2**55))
    print("same target, r=1:",[(q,check(f,e,e/2**q,1)) for q in (7,10,20,50,90,127)])
    print("noiseless:",check(f,e,F(0),1))

if __name__=="__main__":
    run()

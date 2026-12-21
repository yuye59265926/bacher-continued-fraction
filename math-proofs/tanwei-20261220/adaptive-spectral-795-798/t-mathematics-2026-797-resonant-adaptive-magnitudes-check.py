"""Author cold replay for #797/A320. Standard library only."""
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from itertools import permutations
from pathlib import Path
import random
import runpy

A=runpy.run_path(str(Path(__file__).with_name("t-tool-2026-resonant-adaptive-magnitudes.py")))
dot,norm,unit,basis=(A[k] for k in ("dot","norm","unit","basis"))
dist,T,readout=(A[k] for k in ("phase_distance","thresholds","spectrum_rank_one_resonant"))
recover,small,pair=(A[k] for k in ("recover","recover_fixed3","fixed_prefix_pair"))


def true_matrix_at(x,w,t):
    n=len(x)
    B=[[F(int(i==j))*t-x[i]*x[j]-w[i]*w[j] for j in range(n)] for i in range(n)]
    val=F(0)
    for p in permutations(range(n)):
        inv=sum(p[i]>p[j] for i in range(n) for j in range(i+1,n))
        z=F((-1)**inv)
        for i,j in enumerate(p):
            z*=B[i][j]
        val+=z
    return val


def scenario(x,eps,mode,phase=0):
    n=len(x); idx=0
    def oracle(w):
        nonlocal idx
        # Use extreme eigenvalues of the true update, then add bounded noise.
        lam=readout(x,w)
        s=D((-1)**(idx+phase))
        idx+=1
        reported_top=lam[-1]+s*eps
        reported_bottom=lam[-2]-s*eps
        return (reported_top-reported_bottom)/2
    if mode=="special":
        out=small(oracle,precision=100)
        assert idx==3
        return dist(x,out)
    out,c,anchor=recover(n,oracle,precision=100)
    assert c==idx==n
    return dist(x,out),anchor


def run():
    with localcontext() as ctx:
        ctx.prec=100
        tested=0
        r=random.Random(797)
        for n in range(2,8):
            th=T(n)
            for anchor in range(n):
                for q in range(4):
                    raw=[D(0)]*n
                    for i in range(anchor):
                        raw[i]=th[i]*D(r.choice((-3,-2,-1,0,1,2,3)))/100
                    raw[anchor]=D((-1)**q)
                    for i in range(anchor+1,n):
                        raw[i]=D(r.choice((-3,-2,-1,0,1,2,3)))/11
                    x=unit(tuple(raw))
                    eps=th[0]*D('1e-15')
                    err,label=scenario(x,eps,"general",q)
                    assert label==(anchor if anchor<n-1 else None),(n,anchor,label)
                    assert err<=D(1000000)*eps/th[0],(n,label,err)
                    err0,label0=scenario(x,D(0),"general",q)
                    assert label0==label and err0<D('1e-72')
                    tested+=2
        for n in (2,3,5,7):
            for _ in range(8):
                x=unit(tuple(D(r.randrange(-50,51)) for _ in range(n)))
                eps=T(n)[0]*D('1e-13')
                err,_=scenario(x,eps,"general",r.randrange(4))
                assert err<=D(1000000)*eps/T(n)[0]
                tested+=1

        special=0
        for z in ((1,0,0),(0,1,0),(0,0,1),(1,-1,0),(2,1,1),(1,2,-2),
                  (-1,0,8),(D('1e-5'),-D('0.02'),1),(1,-D('1e-8'),1),(D('1e-9'),1,2)):
            x=unit(tuple(map(D,z)))
            for eps in (D(0),D('1e-14'),D('1e-35')):
                err=scenario(x,eps,"special")
                assert err<=D(20000)*eps+D('1e-74')
                special+=1

        # Full true character polynomials are checked independently of readout.
        polys=0
        for x,w in (((F(3,5),F(4,5),F(0),F(0)),(F(1,3),F(2,3),F(2,3),F(0))),
                    ((F(1),F(0),F(0),F(0)),(F(0),F(0),F(1),F(0))),
                    ((F(1,2),F(1,2),F(1,2),F(1,2)),(F(1,2),F(1,2),F(1,2),F(1,2)))):
            m=abs(sum(a*b for a,b in zip(x,w)))
            for t in map(F,(-2,-1,0,1,2,3,F(1,2))):
                assert true_matrix_at(x,w,t)==t*t*((t-1)**2-m*m)
                polys+=1

        h,e,z=basis(4,0),basis(4,1),basis(4,3)
        V=[unit(tuple(map(D,v))) for v in ((0,1,1,0),(1,0,1,0),(1,0,-1,0))]
        lower={}
        for j in (8,12,24,40):
            eps=D(10)**(-j)
            t=(eps.sqrt()**3).sqrt()
            p=tuple((1-t*t).sqrt()*a+t*b for a,b in zip(h,e))
            for lambda0 in (D(0),eps.sqrt().sqrt(),D(12)*eps.sqrt().sqrt(),D(1)):
                w=unit((D(1),D(1),D(0),lambda0))
                x,y,branch=pair(h,e,z,w,eps)
                lower[branch]=lower.get(branch,0)+1
                assert dist(x,y)>t/5
                assert abs(abs(dot(x,w))-abs(dot(y,w)))<=2*eps
                for v in V:
                    fake=readout(p,v)
                    assert max(abs(o-q) for o,q in zip(fake,readout(x,v)))<=eps
                    assert max(abs(o-q) for o,q in zip(fake,readout(y,v)))<=eps
        assert len(lower)==2
        print("PASS #797/A320:",tested,"n-read exact/noisy adaptive demonstrations;",
              special,"fixed-prefix n=3 controls;",polys,"independent rational determinant values;",
              lower,"true fixed-prefix lower-bound controls.")

if __name__=="__main__":
    run()

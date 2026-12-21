"""Cold author replay #918/A441. All numerical inequalities exact Fraction."""
from fractions import Fraction as F
from pathlib import Path
from math import isqrt
from runpy import run_path
import random

TOOL="t-tool-2026-ordered-tilt-mixture-tv-certificates.py"


def mk_mix(T,p,w):
    return tuple(sum((u*T.q(v)[i] for u,v in zip(w,p)),F(0))
                 for i in range(len(T.t)))


def root_box(x,bits):
    s=1<<bits
    k=isqrt(x*s*s)
    return F(k,s),F(k+1,s)


def main():
    A=run_path(str(Path(__file__).with_name(TOOL)))
    Tilt,hg,tv=A["OrderedTilt"],A["hypergeom"],A["tv"]
    rng=random.Random(918441)
    B=Tilt.binom(2)
    P=(F(1,5),F(7,10),F(1,10))
    R=B.project(P)
    assert R["parameter"]==(F(1,2),F(1,2)) and R["value"]==(F(1,5),F(1,5))
    assert R["contact"]==(0,1,0) and R["kappa"]==F(1,4)
    for k in range(5,35):
        e=F(1,2**k)
        aud=A["mixture_audit"](B,P,F(1,2),R["contact"],[(1,F(1,2)+e)])
        assert aud["observed_excess"]==2*e*e
        assert tv(B.q(F(1,2)+e),B.q(F(1,2)))>=e
    try:B.project((F(1,3),)*3)
    except ValueError:pass
    else:raise AssertionError("ordinary log concavity is not relative")
    T=Tilt((0,1,3,4),(1,2,2,1))
    S=(F(1,10),F(2,5),F(2,5),F(1,10))
    R2=T.project(S)
    assert R2["parameter"]==(F(1,2),F(1,2))
    assert R2["value"]==(F(2,15),F(2,15)) and R2["kappa"]==F(2,3)
    # Smooth chi-squared supporting witness, unnormalised score range allowed.
    Q=T.q(F(1,2));W=tuple((s/q)**2-1 for s,q in zip(S,Q))
    cur=-sum(q*(w-sum(a*b for a,b in zip(Q,W)))*t*t
             for q,w,t in zip(Q,W,T.t))
    assert cur>0 and T._slope(Q,W)==0
    def php(P,Q):
        return sum((p-q)**2/q for p,q in zip(P,Q))
    for j in range(1,60):
        Z=mk_mix(T,(F(j,61),F(j+1,61),F(1,2)),(F(1,3),)*3)
        expect=sum(w*(q-z) for q,z,w in zip(Q,Z,W))
        assert php(S,Z)-php(S,Q)>=expect>0
    # Exact non-moment-matched hypergeometric proof calibrated rationally.
    H=hg(3,1,2)
    R=B.project(H,32)
    a,b=root_box(3,80)
    assert R["parameter"][0]<1-1/a<1-1/b<R["parameter"][1]
    assert R["value"][0]<=F(4,3)-2/a<F(4,3)-2/b<=R["value"][1]
    assert R["value"][1]<tv(H,B.q(F(1,3)))
    # Exact endpoint and matched law handling.
    assert B.project((1,0,0))["value"]==(0,0)
    assert B.project((0,0,1))["parameter"]==(1,1)
    assert B.project(B.q(F(3,4)),8)["value"]==(0,0)

    total=0;certs=0
    for k in range(260):
        if k<120:
            n=3+k%6; t=[0]
            for j in range(n-1):t.append(t[-1]+rng.randrange(1,4))
            w=[F(rng.randrange(1,11),rng.randrange(1,8)) for x in t]
            T=Tilt(t,w)
            rates=sorted((rng.choice((F(1,3),F(2,3),F(1),F(3,2),F(2)))
                          for _ in range(n-1)),reverse=True)
            u=[F(1)]
            for i,x in enumerate(rates):u.append(u[-1]*x**(t[i+1]-t[i]))
            a=rng.randrange(n-1);b=rng.randrange(a+1,n)
            v=[w[i]*u[i] if a<=i<=b else 0 for i in range(n)]
            S=tuple(x/sum(v) for x in v)
        else:
            N=rng.randrange(3,35); K=rng.randrange(1,N); n=rng.randrange(2,N)
            T=Tilt.binom(n);S=hg(N,K,n)
        assert T.rel_log_concave(S)
        R=T.project(S,24)
        assert R["parameter"][1]-R["parameter"][0]<=F(1,1<<24)
        for j in range(8):
            p=[F(rng.randrange(41),40) for _ in range(3)]
            a=[rng.randrange(1,8) for _ in range(3)]
            w=[F(v,sum(a)) for v in a]
            Z=mk_mix(T,p,w)
            assert tv(S,Z)>=R["value"][0]
            total+=1
            if R.get("kappa"):
                A["mixture_audit"](T,S,R["parameter"][0],R["contact"],list(zip(w,p)))
                certs+=1
    # Tests explicitly exercise the quantitative rational certificate off grid.
    for k in range(90):
        p=[F(rng.randrange(41),40) for _ in range(5)]
        a=[rng.randrange(1,8) for _ in range(5)]
        w=[F(v,sum(a)) for v in a]
        A["mixture_audit"](Tilt((0,1,3,4),(1,2,2,1)),(F(1,10),F(2,5),F(2,5),F(1,10)),
            F(1,2),(0,1,1,0),list(zip(w,p)))
    print("PASS: 260 tilt/count profiles,",total,"mixture comparisons,",certs+120,
          "curvature audits, 59 smooth-divergence controls, and exact countercontrols.")


if __name__=="__main__":
    main()

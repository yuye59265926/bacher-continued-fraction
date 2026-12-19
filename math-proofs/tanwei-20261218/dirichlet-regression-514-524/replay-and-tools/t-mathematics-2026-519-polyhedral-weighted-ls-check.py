#!/usr/bin/env python3
"""Replay polyhedral active faces, data sensitivity and a curved-boundary counter."""
import io, json, random, runpy, sys
from contextlib import redirect_stdout
from fractions import Fraction as F
from os.path import dirname, join
from polyhedral_wls_certificate import analyze, solve


def v(r):return tuple(map(F,r))


def direct_box(A,b,W):
    p=sum(w*a*a for w,(a,z) in zip(W,A))
    q=sum(w*a*z for w,(a,z) in zip(W,A))
    r=sum(w*z*z for w,(a,z) in zip(W,A))
    t=sum(w*a*k for w,(a,z),k in zip(W,A,b))
    s=sum(w*z*k for w,(a,z),k in zip(W,A,b))
    D=p*r-q*q
    X=[((t*r-s*q)/D,(s*p-t*q)/D)]
    def clip(a):return min(F(1),max(F(0),a))
    for u in (F(0),F(1)):
        X.extend(((u,clip((s-q*u)/r)),(clip((t-q*u)/p),u)))
    def cost(x):
        u,z=x
        return sum(w*(a*u+d*z-k)**2 for w,(a,d),k in zip(W,A,b))
    return min((x for x in X if all(0<=y<=1 for y in x)),key=cost)


def main():
    C=[v(a) for a in [(-1,0),(0,-1),(1,0),(0,1)]]
    d=v([0,0,1,1])
    rng=random.Random(1837519)
    jface=ifix=0
    for k in range(65):
        A=[v(row) for row in [(1,0),(0,1)]+[(rng.randrange(-3,4),rng.randrange(-3,4)) for _ in range(2)]]
        b=v(rng.randrange(-5,6) for _ in A)
        W=[tuple(F(rng.randint(1,5),2**rng.randrange(13)) for _ in A) for _ in range(3)]
        out=analyze({"A":A,"b":b,"C":C,"d":d,"weights":W,"mix":[1,3,2]})
        Z=v(out["mixed_weights"]);M=F(out["data_lipschitz_bound"])
        for w,x in zip(W,out["positions"]):
            assert v(x)==direct_box(A,b,w)
        x=direct_box(A,b,Z)
        assert v(out["mixed_position"])==x
        e=tuple(F(rng.randrange(-6,7),13) for _ in A)
        b1=tuple(a+z for a,z in zip(b,e))
        y=direct_box(A,b1,Z)
        assert max(abs(a-z) for a,z in zip(x,y))<=M*max(map(abs,e))
        if out["joint_face"] is not None:
            assert F(out["observed_distance"])<=F(out["a_posteriori_mixture_bound"])
            jface+=1
        else:
            ifix+=1
    print("65 box ensembles, 260 independent minimizers, 65 data slopes",
          "joint faces:",jface,"incompatible:",ifix)

    raw={"A":[[1],[1]],"b":[-1,2],"C":[[-1],[1]],"d":[0,1],"weights":[[9,1],[1,9]]}
    O=analyze(raw)
    assert O["positions"]==[["0"],["1"]] and O["joint_face"] is None
    assert O["mixed_position"]==["1/2"]
    s={"A":[[1,0],[0,1]],"b":[2,1],
       "C":[[-1,0],[0,-1],[1,1]],"d":[0,0,1],"weights":[[1,3],[2,3]]}
    o=analyze(s)
    assert o["joint_face"] is not None and o["response_shift"] is not None
    s2={"A":[[1,0],[1,0],[0,1],[0,1]],"b":[0,1,0,1],
        "C":C,"d":d,"weights":[[1,1,1,2],[1,2,1,1]]}
    V=analyze(s2)
    assert V["positions"]==[["1/2","2/3"],["2/3","1/2"]]
    assert V["mixed_position"]==["3/5","3/5"]
    print("named common-face, incompatible-face and nonconvex controls")

    for k in range(2,12):
        t=F(1,2**k)
        for y,bx in ((t,F(0)),(2*t,F(15,4)*t*t)):
            x=y*y;by=3*t;mu=x-bx
            assert mu>0 and 0<x<1 and 0<y<1
            assert x-bx-mu==0
            assert t*t*(y-by)+mu*(2*y)==0
        assert t/(F(15,4)*t*t)==4/(15*t)
    print("10 curved boundary data amplification scales")

    for bad in (dict(s,weights=[[0,1]]),dict(s,weights=[[-1,3]]),
                dict(s,d=[-1,0,0]),dict(s,b=[0])):
        try:
            analyze(bad)
        except ValueError:
            pass
        else:
            raise AssertionError("invalid input passed")
    old=sys.argv[:];out=io.StringIO()
    try:
        sys.argv=["polyhedral_wls_certificate.py","--example"]
        with redirect_stdout(out):
            runpy.run_path(join(dirname(__file__),"polyhedral_wls_certificate.py"),run_name="__main__")
    finally:
        sys.argv=old
    assert analyze(json.loads(out.getvalue()))["joint_face"] is not None
    print("4 rejects and CLI passed")


if __name__=="__main__":
    main()

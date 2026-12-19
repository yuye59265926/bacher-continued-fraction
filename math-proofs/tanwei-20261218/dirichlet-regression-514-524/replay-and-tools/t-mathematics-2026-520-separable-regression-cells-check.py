#!/usr/bin/env python3
"""Exact signed-cell, independent quadratic and flat-curvature replay."""
from fractions import Fraction as F
from itertools import product
from contextlib import redirect_stdout
from os.path import dirname, join
import io, json, random, runpy, sys
from residual_sign_cells import analyze, dot, v


def box_reference(A,b,W):
    P=sum(w*a*a for w,(a,c) in zip(W,A))
    R=sum(w*c*c for w,(a,c) in zip(W,A))
    Q=sum(w*a*c for w,(a,c) in zip(W,A))
    T=sum(w*a*d for w,(a,c),d in zip(W,A,b))
    S=sum(w*c*d for w,(a,c),d in zip(W,A,b))
    D=P*R-Q*Q
    X=[((T*R-S*Q)/D,(P*S-T*Q)/D)]
    def clip(z):return min(F(1),max(F(-1),z))
    for z in (F(-1),F(1)):
        X.extend(((z,clip((S-Q*z)/R)),(clip((T-Q*z)/P),z)))
    return min((p for p in X if max(map(abs,p))<=1),
               key=lambda x:sum(w*(dot(a,x)-z)**2 for w,a,z in zip(W,A,b)))


def verify(D,p,O):
    A=[v(a) for a in D["A"]];b=v(D["b"]);C=[v(a) for a in D["C"]];d=v(D["d"])
    assert all(dot(row,p)<=z for row,z in zip(C,d))
    r=[dot(a,p)-t for a,t in zip(A,b)]
    J=[i for i,(row,z) in enumerate(zip(C,d)) if dot(row,p)==z]
    if O["feasible"]:
        loads={int(i):F(t) for i,t in O["normal_loads"].items()}
        assert set(loads)==set(J) and all(t>=0 for t in loads.values())
        for k,W in O["weights_by_power"].items():
            assert all(u>0 for u in v(W))
            for j in range(len(p)):
                assert sum(w*a[j]*t**(int(k)-1) for w,a,t in zip(v(W),A,r)) + sum(
                    u*C[i][j] for i,u in loads.items())==0
    else:
        z=v(O["tangent_descent"])
        assert all(dot(C[i],z)<=0 for i in J)
        vls=[dot(a,z)*(1 if t>0 else -1) for a,t in zip(A,r) if t]
        assert max(vls)<=0 and min(vls)<0


def main():
    rng=random.Random(1841520)
    C=[(-1,0),(0,-1),(1,0),(0,1)]
    d=[1]*4
    good=bad=transfers=0
    for k in range(90):
        A=[(1,0),(0,1)]+[(rng.randrange(-3,4),rng.randrange(-3,4)) for _ in range(2)]
        b=[rng.randrange(-3,4) for _ in A]
        W=[F(rng.randrange(1,9),rng.randrange(1,8)) for _ in A]
        t=box_reference(A,b,W)
        D={"A":A,"b":b,"C":C,"d":d,"powers":[2,4,6]}
        for j,p in enumerate((t,tuple(F(rng.randrange(-4,5),4) for _ in range(2)))):
            O=analyze(dict(D,point=p))
            if j==0:assert O["feasible"]
            verify(D,p,O)
            if O["feasible"]:
                good+=1
                for a in range(2):
                    q=list(p)
                    q[a]+=F(1,137)
                    if max(map(abs,q))>1:continue
                    R=analyze(dict(D,point=q))
                    if R.get("cell")==O["cell"]:
                        assert R["feasible"] and R["signed_loads"]==O["signed_loads"]
                        verify(D,q,R)
                        transfers+=1
            else:bad+=1
    print("90 independent box optimizers and random probes:",good,bad,transfers)

    S={"A":[[1],[1]],"b":[-1,1],"C":[[-1],[1]],"d":[0,2],"mode":"catalogue_1d"}
    C1=analyze(S)["cells"]
    assert [s.get("point",s.get("open_interval")) for s in C1 if s["feasible"]]==["0",["0","1"]]
    X={"A":[[1],[1]],"b":[0,1],"point":[0]}
    assert not analyze(X)["feasible"]
    # Tied weights (2,1): smooth square x=1/3 is not a quartic optimum.
    assert 2*F(1,3)+F(-2,3)==0 and 2*F(1,3)**3+F(-2,3)**3!=0
    # Nonsmooth but strongly convex |r|+r^2: x=0 is a unique minimizer at (4,1).
    assert 4*F(3,4)-3==0 and F(3,4)<=1
    print("cell endpoints and tied / nonsmooth scope controls")

    for j in range(1,41):
        a=F(j,13);b=F(j+8,19)
        W=(a**3,b**3)
        r0=(F(j-9,8),F(j+3,12))
        r1=(r0[0]+F(j%3,5),r0[1]+F(j%7,12))
        x=(a*r0[0]+b*r0[1])/(a+b)
        y=(a*r1[0]+b*r1[1])/(a+b)
        R=[x-z for z in r0];S=[y-z for z in r1]
        assert sum(w*t**3 for w,t in zip(W,R))==0
        assert sum(w*t**3 for w,t in zip(W,S))==0
        slopes=[(s**3-r**3)/(s-r) if s!=r else F(1) for s,r in zip(S,R)]
        assert all(t>0 for t in slopes)
        M=[w*q for w,q in zip(W,slopes)]
        e=[x-r**3/t for r,t in zip(R,slopes)]
        f=[a+b-c for a,b,c in zip(e,r1,r0)]
        assert sum(w*z for w,z in zip(M,e))/sum(M)==x
        assert sum(w*z for w,z in zip(M,f))/sum(M)==y
        assert abs(x-y)<=max(abs(a-b) for a,b in zip(r0,r1))
    print("40 exact quartic secant reductions, with flat derivative")

    for raw in (dict(X,support=[]),dict(X,point=[0.3]),dict(X,powers=[3]),
                {"A":[[1,1]],"b":[0],"point":[0,0]}):
        try:
            analyze(raw)
        except ValueError:
            pass
        else:
            raise AssertionError("invalid input accepted")
    old=sys.argv[:];out=io.StringIO()
    try:
        sys.argv=["residual_sign_cells.py","--example"]
        with redirect_stdout(out):
            runpy.run_path(join(dirname(__file__),"residual_sign_cells.py"),run_name="__main__")
    finally:
        sys.argv=old
    assert any(s["feasible"] for s in analyze(json.loads(out.getvalue()))["cells"])
    print("4 rejected inputs and CLI passed")


if __name__=="__main__":
    main()

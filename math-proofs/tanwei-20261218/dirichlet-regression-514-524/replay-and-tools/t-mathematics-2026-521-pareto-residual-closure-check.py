#!/usr/bin/env python3
"""Exact replay: independent Pareto vertex check, two-tier paths and controls."""
from fractions import Fraction as F
from itertools import combinations
from contextlib import redirect_stdout
from os.path import dirname, join
import io, json, random, runpy, sys
from pareto_residual_closure import analyze
from residual_sign_cells import dot, sgn, v
from polyhedral_wls_certificate import solve, design_bound


def pareto_box(A,b,x,C,d):
    # Cut the box by all componentwise absolute residual ceilings, enumerate
    # the resulting compact polygon vertices using an independent row-pair formula.
    rh=[dot(a,x)-z for a,z in zip(A,b)]
    R=list(C);T=list(d)
    for a,z,s in zip(A,b,rh):
        R.extend((a,tuple(-u for u in a)))
        T.extend((z+abs(s),-z+abs(s)))
    for i,j in combinations(range(len(R)),2):
        (a,c),(u,v)=R[i],R[j]
        D=a*v-c*u
        if not D:continue
        x0=((T[i]*v-c*T[j])/D,(a*T[j]-T[i]*u)/D)
        if any(dot(w,x0)>z for w,z in zip(R,T)):continue
        if any(s and sgn(s)*dot(a,tuple(p-q for p,q in zip(x0,x)))<0
               for s,a in zip(rh,A)):
            return False
    return True


def main():
    rng=random.Random(1846521)
    counts={"closure_only":0,"exact_member":0,"dominated":0}
    P=[v(a) for a in [(-1,0),(0,-1),(1,0),(0,1)]]
    d=v([1]*4)
    for j in range(108):
        A=[v(a) for a in [(1,0),(0,1)]+[(rng.randrange(-3,4),rng.randrange(-3,4)) for _ in range(2)]]
        x=v((F(rng.randrange(-4,5),4),F(rng.randrange(-4,5),4)))
        b=v([dot(A[0],x) if j%3 else rng.randint(-2,2),
             dot(A[1],x) if j%4==1 else rng.randint(-2,2),
             rng.randint(-3,3),rng.randint(-3,3)])
        t=F(1,127)
        S={"A":A,"b":b,"C":P,"d":d,"point":x,"time":t,"powers":[2]}
        O=analyze(S)
        stat=O["status"];counts[stat]+=1
        assert (stat!="dominated")==pareto_box(A,b,x,P,d)
        if stat=="dominated":
            y=v(O["dominating_point"])
            assert all(dot(a,y)<=z for a,z in zip(P,d))
            orig=[abs(dot(a,x)-z) for a,z in zip(A,b)]
            new=[abs(dot(a,y)-z) for a,z in zip(A,b)]
            assert all(a<=z for a,z in zip(new,orig)) and any(a<z for a,z in zip(new,orig))
        else:
            W=v(O["path"]["2"]["weights"])
            shift=O["path"]["2"]["residual_power_after_response_shift"]
            dq=[F(shift.get(str(i),0)) for i in range(len(A))]
            z=solve(A,tuple(bb-r for bb,r in zip(b,dq)),W,P,d)
            assert z==x
            z=solve(A,b,W,P,d)
            M,_,_=design_bound(A,b,P,d)
            assert max(abs(a-b) for a,b in zip(z,x))<=M*max(map(abs,dq))
            # LAD zero-row subgradient certificate.
            zload=O["zero_row_multipliers"]
            Wlad=v(O["positive_LAD_weights"])
            assert all(F(abs(F(t)))<Wlad[int(i)] for i,t in zload.items())
    assert all(counts.values())
    print("108 independent Pareto polygon checks and certified paths:",counts)

    raw={"A":[[1],[1]],"b":[0,1],"point":[0],"powers":[2,4,6,8]}
    O=analyze(raw)
    assert O["status"]=="closure_only" and O["zeros"]==[0]
    for k in (2,4,6,8):
        for x in (F(1,4),F(1,10),F(1,100)):
            # First row x^k/k, second row square. Choose t backwards from the exact root.
            t=x**(k-1)/(1-x)
            assert x**(k-1)+t*(x-1)==0
            assert t/2<=x**(k-1)<=t
    print("12 exact smooth-loss sharpness paths and 1D closure-only point")

    # Curved compact perspective counter: dominating point, uniform lower
    # leading loss over y>=3s^2, and rational test point at y=0.
    for s in map(F,("1/10","1/100","1/1000","1/10000")):
        y=3*s*s
        lower=1-2*s*s*(1-y)/(2-y)
        test=1-s*s+F(17,16)*s**4
        assert lower>test and y<1
        x0=(F(0),F(0),F(0));x1=(F(0),F(0),F(1))
        rows=[(1,0,0),(1,0,0),(0,1,0),(0,0,1)]
        b=(1,-1,-1,1)
        assert all(abs(dot(a,x1)-z)<=abs(dot(a,x0)-z) for a,z in zip(rows,b))
        assert abs(dot(rows[-1],x1)-b[-1])<abs(dot(rows[-1],x0)-b[-1])
    print("4 exact curved-boundary gap parameter checks")

    for R in (dict(raw,time=0),dict(raw,support=[]),dict(raw,point=[1,2])):
        try:
            analyze(R)
        except ValueError:
            pass
        else:
            raise AssertionError("bad input accepted")
    old=sys.argv[:];out=io.StringIO()
    try:
        sys.argv=["pareto_residual_closure.py","--example"]
        with redirect_stdout(out):
            runpy.run_path(join(dirname(__file__),"pareto_residual_closure.py"),run_name="__main__")
    finally:
        sys.argv=old
    assert analyze(json.loads(out.getvalue()))["status"]=="closure_only"
    print("3 invalid inputs and CLI passed")


if __name__=="__main__":
    main()

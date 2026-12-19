#!/usr/bin/env python3
"""Exact closure/Pareto certificate for full-independent supported row weights.
Uses residual_sign_cells.py from A43 for the rational cone primitive.
Input: A,b,C,d,point, optional support and powers (even), time > 0.
Output exact-member versus closure-only versus dominated, and a two-tier
schedule. A closure-only point needs response perturbation for exact fit
at t>0; the returned unperturbed schedule converges to the point.
"""
import json
import sys
from fractions import Fraction as F
from residual_sign_cells import Spec, cone_projection, dot, frac, fmt, sgn, v


def analyze(D):
    S=Spec(D)
    x=v(D["point"])
    if len(x)!=S.n:
        raise ValueError("wrong point dimension")
    time=frac(D.get("time","1/100"))
    if time<=0:
        raise ValueError("time must be strictly positive")
    if any(dot(c,x)>d for c,d in zip(S.C,S.d)):
        return {"status":"outside_constraints"}
    original=S.query(x)
    I=S.S
    r=[dot(a,x)-b for a,b in zip(S.A,S.b)]
    Z=[i for i in I if not r[i]]
    N=[i for i in I if r[i]]
    J=[j for j,(a,b) in enumerate(zip(S.C,S.d)) if dot(a,x)==b]
    Q=[tuple(sgn(r[i])*z for z in S.A[i]) for i in N]
    B=tuple(-sum((q[k] for q in Q),F(0)) for k in range(S.n))
    A=Q+[S.C[j] for j in J]+[S.A[i] for i in Z]+[tuple(-z for z in S.A[i]) for i in Z]
    alpha,e=cone_projection(A,B)
    if any(e):
        assert not original["feasible"]
        assert all(dot(q,e)<=0 for q in Q) and any(dot(q,e)<0 for q in Q)
        assert all(dot(S.A[i],e)==0 for i in Z)
        t=F(1)
        for a,d in zip(S.C,S.d):
            v0=dot(a,e)
            if v0>0:
                t=min(t,(d-dot(a,x))/(2*v0))
        for i in N:
            d0=dot(S.A[i],e)
            if d0:
                t=min(t,abs(r[i])/(2*abs(d0)))
        assert t>0
        y=tuple(a+t*z for a,z in zip(x,e))
        R=[abs(dot(S.A[i],y)-S.b[i]) for i in I]
        assert all(a<=abs(r[i]) for a,i in zip(R,I)) and any(a<abs(r[i]) for a,i in zip(R,I))
        assert all(dot(a,y)<=d for a,d in zip(S.C,S.d))
        return {"status":"dominated","dominating_point":fmt(y),"direction":fmt(e)}
    num=len(N); k=len(J)
    g={i:1+t for i,t in zip(N,alpha)}
    mu={j:alpha[num+l] for l,j in enumerate(J)}
    kap={i:alpha[num+k+l]-alpha[num+k+len(Z)+l] for l,i in enumerate(Z)}
    assert all(sum((g[i]*sgn(r[i])*S.A[i][a] for i in N),F(0))+
               sum((mu[i]*S.C[i][a] for i in J),F(0))+
               sum((kap[i]*S.A[i][a] for i in Z),F(0))==0 for a in range(S.n))
    modes={}
    for p in S.powers:
        w=[time*g[i]/abs(r[i])**(p-1) if i in g else F(1) if i in kap else F(0)
           for i in range(len(S.A))]
        modes[str(p)]={"weights":fmt(w),
                       "residual_power_after_response_shift":{str(i):str(time*t) for i,t in kap.items()},
                       "accuracy_note":"shift_i^(p-1) equals the listed signed number"}
    lad=[g[i] if i in g else 1+abs(kap[i]) if i in kap else F(0) for i in range(len(S.A))]
    return {"status":"exact_member" if original["feasible"] else "closure_only",
            "zeros":Z,"nonzeros":N,
            "signed_magnitudes":{str(i):str(a) for i,a in g.items()},
            "normal_multipliers":{str(i):str(a) for i,a in mu.items()},
            "zero_row_multipliers":{str(i):str(a) for i,a in kap.items()},
            "positive_LAD_weights":fmt(lad),"time":str(time),"path":modes}


if __name__=="__main__":
    if sys.argv[1:]==["--example"]:
        print(json.dumps({"A":[[1],[1]],"b":[0,1],"point":[0],"powers":[2,4]}))
    else:
        print(json.dumps(analyze(json.load(sys.stdin)),indent=2))

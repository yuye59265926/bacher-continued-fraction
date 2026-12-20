"""Exact leading-loss coefficient for a fixed-baseline weak Jacobi graph.

Input beta[v] are positive baseline diagonals with min beta<=1; edges are
(source,target,unscaled_positive_weight). Actual weights are epsilon*s.
The leading loss from min(beta) is 0, coefficient*sqrt(epsilon), or
coefficient*epsilon as classified by edges incident on minimal baselines.
Python standard library only; from_triples is an optional A84 adapter.
JSON CLI: {"beta":[...],"edges":[[u,v,s],...],"L":...,"steps":...}.
"""
from fractions import Fraction as F
from math import isqrt
import json
import sys


def _f(x):
    if isinstance(x,float): raise TypeError("use rational amounts")
    return F(x)


def prepare(beta,edges):
    B=tuple(map(_f,beta))
    if not B or not 0<min(B)<=1:
        raise ValueError("need beta[v]>0 and min beta<=1")
    E=[]
    for i,j,s in edges:
        s=_f(s)
        if not (isinstance(i,int) and isinstance(j,int)
                and 0<=i<len(B) and 0<=j<len(B) and s>0):
            raise ValueError("invalid graph edge")
        E.append((i,j,s))
    b=min(B);g=tuple(x-b for x in B);crit={i for i,h in enumerate(g) if not h}
    internal=[z for z in E if z[0] in crit and z[1] in crit]
    crossing=[z for z in E if (z[0] in crit)!=(z[1] in crit)]
    if internal:
        S=max(z[2] for z in internal)
        caps=[(i,j,F(0),b*s) for i,j,s in internal]
        return dict(regime="sqrt",base=b,gap=g,critical=crit,
                    constraints=caps,S=S,C=F(0),cap=b+S)
    if crossing:
        S=max(z[2] for z in crossing)
        C=b*S/min(h for h in g if h)
        caps=[(i,j,s if j in crit else F(0),
               b*s if (i in crit)!=(j in crit) else F(0)) for i,j,s in E]
        return dict(regime="linear",base=b,gap=g,critical=crit,
                    constraints=caps,S=S,C=C,cap=S+4*C)
    return dict(regime="flat",base=b,gap=g,critical=crit,
                constraints=[],S=F(0),C=F(0),cap=F(0))


def _passes(P,k,L):
    if P["regime"]=="flat":return True
    crit=P["critical"];g=P["gap"]
    B=[k if i in crit else h for i,h in enumerate(g)]
    y=B[:]
    for n in range(L):
        if any(v is not None and v<0 for v in y):return False
        if n+1==L:return True
        z=[None]*len(B)
        for i,j,d,q in P["constraints"]:
            if y[i] is None: continue
            if q and not y[i]: return False
            w=B[j]-d-(q/y[i] if q else 0)
            if z[j] is None or w<z[j]:z[j]=w
        if all(v is None for v in z):return True
        y=z


def passes(beta,edges,k,L):
    """Exact test of candidate leading coefficient k on L-vertex walks."""
    k=_f(k)
    if k<0 or not isinstance(L,int) or L<1:raise ValueError("bad k or L")
    return _passes(prepare(beta,edges),k,L)


def _sqrt_upper(x,bits=36):
    D=1<<bits
    z=isqrt(x.numerator*D*D//x.denominator)
    return F(z,D) if z*z*x.denominator==x.numerator*D*D else F(z+1,D)


def coefficient(beta,edges,L,steps=24):
    """Exact rational bounds of the true leading coefficient, not t(epsilon)."""
    if not isinstance(L,int) or L<1 or not isinstance(steps,int) or steps<0:
        raise ValueError("invalid window or steps")
    P=prepare(beta,edges)
    lo=F(0); hi=P["cap"]
    if hi:
        for _ in range(steps):
            k=(lo+hi)/2
            if _passes(P,k,L): hi=k
            else:lo=k
    if P["regime"]=="sqrt":
        error=10*_sqrt_upper(P["base"]*P["S"])/(L+1)**2
    elif P["regime"]=="linear":
        S,C=P["S"],P["C"]
        error=40*C/(L+1)**2+20*(S+2*C)/(L+1)**3
    else:error=F(0)
    return dict(regime=P["regime"],base=P["base"],lower=lo,
                upper=min(P["cap"],hi+error),window_upper=hi,error=error)


def from_triples(D,epsilon_ref):
    """Use one positive epsilon_ref triple tensor to read fixed-pair directions.
    The modeled family is K_epsilon=mu+(epsilon/epsilon_ref)*(K_ref-mu).
    Requires A84 (and A83 through its adapter).
    """
    from jacobi_walk import from_triples as graph
    e=_f(epsilon_ref)
    if e<=0:raise ValueError("epsilon_ref must be positive")
    B,E,pairs=graph(D)
    return B,tuple((i,j,s/e) for i,j,s in E),pairs


def _cli():
    x=json.load(sys.stdin)
    print(json.dumps(coefficient(x["beta"],x["edges"],x["L"],x.get("steps",24)),
                     default=str))


if __name__=="__main__":
    _cli()

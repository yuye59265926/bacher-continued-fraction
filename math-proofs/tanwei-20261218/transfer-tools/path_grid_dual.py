#!/usr/bin/env python3
"""Exact dual on an equally timed uniform state grid, #493.

JSON: grid, steps, p (integer rows with even states and reflected times),
kernel [[nonnegative integer weight, [[Chebyshev degree, integer coefficient],...]],...],
and optional denominator (default 10^8), refine (multiple of grid), n
(integer >=2 or "infty"). Computes the pointwise minimum by exact integer
dynamic programming; arcsine integration and snapping loss are certified.
Returns transport lower PER SKELETON EDGE of all-negative equal K_n.
"""
import json
import sys
from math import isqrt,lcm
from fractions import Fraction as F
from functools import lru_cache


def roots(x,Q=10**24):
    v=x*Q*Q
    a=isqrt(v.numerator//v.denominator)
    l=F(a,Q)
    return l,l if l*l==x else F(a+1,Q)


def at(x,limit=42):
    x2=x*x
    p=x
    h=F(0)
    for k in range(limit):
        h+=p/(2*k+1)
        p*=-x2
    u=h+p/(2*limit+1)
    return min(h,u),max(h,u)


@lru_cache(maxsize=1)
def pis():
    a,b=at(F(1,5),32);c,d=at(F(1,239),32)
    Q=10**26
    p,P=(16*a-4*d)*Q,(16*b-4*c)*Q
    return F(p.numerator//p.denominator,Q),F(-((-P.numerator)//P.denominator),Q)


def round_pair(l,h,Q=10**22):
    a,b=l*Q,h*Q
    return F(a.numerator//a.denominator,Q),F(-((-b.numerator)//b.denominator),Q)


def f_mu(x):
    # CDF & truncated first moment, each enclosed with exact fractions.
    p,P=pis()
    a,b=roots(1-x*x)
    l,u=-b/p,-a/P
    if x in (-1,1): return (F((1+x)/2),F((1+x)/2)),(l,u)
    if not x: return (F(1,2),F(1,2)),(l,u)
    q0,q1=abs(x)/(1+b),abs(x)/(1+a)
    r0=q0/(1+roots(1+q0*q0)[1])
    r1=q1/(1+roots(1+q1*q1)[0])
    r0,r1=round_pair(r0,r1)
    y,z=4*at(r0)[0]/P,4*at(r1)[1]/p
    c,d=(F(1,2)+y,F(1,2)+z) if x>0 else (F(1,2)-z,F(1,2)-y)
    return round_pair(c,d),round_pair(l,u)


@lru_cache(maxsize=8)
def masses(M):
    x=[F(2*i-M,M) for i in range(M+1)]
    vals=[f_mu(y) for y in x]
    rho=[[F(0),F(0)] for i in x]
    for i in range(M):
        (a,A),(b,B)=vals[i]
        (c,C),(d,D)=vals[i+1]
        p,P=c-A,C-a
        q,Q=d-B,D-b
        # Weight on right = (E[X 1_cell]-left*mass)/step.
        r,R=q+min(-x[i]*p,-x[i]*P),Q+max(-x[i]*p,-x[i]*P)
        l,L=-Q+min(x[i+1]*p,x[i+1]*P),-q+max(x[i+1]*p,x[i+1]*P)
        rho[i][0]+=l*M/2;rho[i][1]+=L*M/2
        rho[i+1][0]+=r*M/2;rho[i+1][1]+=R*M/2
    return tuple((max(F(0),a),min(F(1),b)) for a,b in rho)


def dot_bounds(v,m):
    return (sum((min(x*a,x*b) for x,(a,b) in zip(v,m)),F(0)),
            sum((max(x*a,x*b) for x,(a,b) in zip(v,m)),F(0)))


def envelope(f,C):
    # Lower envelope of equal-curvature parabolas on the integer line.
    sites=[];start=[]
    for i,v in enumerate(f):
        while sites:
            j=sites[-1]
            a=v-f[j]+C*(i*i-j*j)
            b=2*C*(i-j)
            k=-((-a)//b)
            if len(sites)==1 or k>start[-1]:break
            sites.pop();start.pop()
        if sites: sites.append(i);start.append(k)
        else: sites.append(i);start.append(None)
    out=[];pos=0
    for i in range(len(f)):
        while pos+1<len(sites) and start[pos+1]<=i:pos+=1
        j=sites[pos]
        out.append(f[j]+C*(i-j)**2)
    return out


def vector_values(terms,M,degree):
    out=[]
    for j in range(M+1):
        x=2*j-M
        t=[1,x]
        for i in range(2,degree+1): t.append(2*x*t[-1]-M*M*t[-2])
        out.append(sum(a*t[d]*M**(degree-d) for d,a in terms))
    return out


def verify(spec):
    g,k=spec["grid"],spec["steps"]
    M=spec.get("refine",g)
    den=spec.get("denominator",10**8)
    n=spec.get("n","infty")
    if any(type(q) is not int or q<1 for q in (g,k,M,den)) or g%2 or M%g:
        raise ValueError("positive steps, even base grid, integer refinement required")
    if n!="infty" and (type(n) is not int or n<2):
        raise ValueError("n>=2 or infty required")
    raw=spec["p"]
    if len(raw)!=k//2+1 or any(len(v)!=g//2+1 or any(type(c) is not int for c in v) for v in raw):
        raise ValueError("invalid potential coefficient layout")
    ker=spec.get("kernel",[])
    for w,terms in ker:
        if type(w) is not int or w<0 or any(type(d) is not int or d<0 or type(v) is not int for d,v in terms):
            raise ValueError("invalid Chebyshev kernel")
    deg=max((d for w,terms in ker for d,v in terms),default=0)
    if deg>32:raise ValueError("degree at most 32")
    R=M//g
    D=lcm(M*M,den*R)
    B=D*(4*k)//(M*M)
    P=[]
    for pos in range(k+1):
        src=raw[min(pos,k-pos)]
        row=[]
        for i in range(M+1):
            j,r=divmod(abs(i-M//2),R)
            v=src[j]*(R-r)+(src[j+1]*r if r else 0)
            row.append(v*(D//(den*R)))
        P.append(row)
    S=M**deg
    factors=[(w,vector_values(terms,M,deg)) for w,terms in ker if w and terms]
    DD=lcm(D,den*S*S)
    dp_scale,h_scale=DD//D,DD//(den*S*S)
    bmin=None
    for i in range(M+1):
        Z=[B*(i-j)**2-P[0][i]-P[1][j] for j in range(M+1)]
        for p in P[2:]:
            Z=[z-v for z,v in zip(envelope(Z,B),p)]
        h=[(w*v[i],v) for w,v in factors if v[i]]
        vmin=min(z*dp_scale-h_scale*sum(w*v[M-j] for w,v in h) for j,z in enumerate(Z))
        bmin=vmin if bmin is None else min(bmin,vmin)
    rho=masses(M)
    a=F(bmin,DD)
    for row in P: a+=dot_bounds([F(i,D) for i in row],rho)[0]
    for w,v in factors:
        x,y=dot_bounds([F(t,S) for t in v],rho)
        q=min(x*x,y*y) if x*y>0 else F(0)
        if n!="infty":
            z=dot_bounds([F(t*t,S*S) for t in v],rho)[1]
            q=(n*q-z)/(n-1)
        a+=F(w,den)*q
    x=[F(2*i-M,M) for i in range(M+1)]
    var=max(F(0),dot_bounds([v*v for v in x],rho)[1]-F(1,2))
    val=max(F(0),(a-2*k*k*var)/8)
    def fl(t):
        Q=10**14
        h=t*Q
        return str(F(h.numerator//h.denominator,Q))
    return {"per_edge_lower":fl(val),"discrete_energy_lower":fl(a),
            "snapping_energy_upper":str(-F(fl(-2*k*k*var))),
            "verified_points":M+1,"time_segments":k,"pointwise_residual":str(F(bmin,DD))}


def main():
    if sys.argv[1:]==["--example"]:
        # Two arcs; a single odd endpoint feature. Tiny exact demo.
        print(json.dumps({"grid":4,"steps":2,"denominator":12,
            "p":[[0,2,8],[0,3,12]],"kernel":[[32,[[1,1]]]],"refine":16}))
    elif len(sys.argv)==1:
        print(json.dumps(verify(json.load(sys.stdin))))
    else: raise SystemExit("usage: path_grid_dual.py [--example]")


if __name__=="__main__":
    main()

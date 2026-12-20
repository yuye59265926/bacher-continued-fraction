"""A206: rational triangular true-shell atom, rectangle CDF and inverse queries.

Model h_A=max(0,x,y), h_B=max(0,x/a,y/b), 0<a<=b.
Observation coordinates U=y,V=x/a; physical output of shell_point is x,y.
Curvatures for atomic_pushforward are finite lists (threshold, mass).
inverse_queries returns pairs (numerator query, denominator query) of F(U,V)
whose product recovers the requested relative cumulative if it is positive.
No inversion is attempted at a=b; that is a genuine identifiability failure.
"""
from fractions import Fraction as F
from collections import defaultdict


def geo(a,b):
    a,b=F(a),F(b)
    if not 0<a<=b:
        raise ValueError("need 0<a<=b")
    return a,b


def shell_point(a,b,s,t):
    a,b=geo(a,b)
    s,t=F(s),F(t)
    if min(s,t)<0:
        raise ValueError("thresholds must be nonnegative")
    return (max(a*t,a*s/b),max(a*t,s)),F(1,2)/a


def atomic_pushforward(a,b,first,second):
    a,b=geo(a,b)
    L=[(F(t),F(w)) for t,w in first]
    M=[(F(t),F(w)) for t,w in second]
    if any(t<0 or w<0 for t,w in L+M):
        raise ValueError("thresholds and masses must be nonnegative")
    ans=defaultdict(F)
    for s,w in L:
        for t,v in M:
            p,weight=shell_point(a,b,s,t)
            if w*v:
                ans[p]+=w*v*weight
    return dict(sorted(ans.items()))


def observation_cut(a,b,u,v):
    """Recover the two input CDF cutoffs and physical mass factor."""
    a,b=geo(a,b)
    u,v=F(u),F(v)
    if min(u,v)<0:
        raise ValueError("nonnegative observation coordinates required")
    return min(u,b*v),min(v,u/a),F(1,2)/a


def inverse_queries(a,b,color,start,end):
    """The queries recover N_color(end)/N_color(start); positives required."""
    a,b=geo(a,b)
    if a==b or color not in (1,2):
        raise ValueError("open band and color 1 or 2 required")
    start,end=F(start),F(end)
    if min(start,end)<=0:
        raise ValueError("positive endpoint scales required")
    if end<start:
        return [(d,n) for n,d in inverse_queries(a,b,color,end,start)]
    growth=(1+b/a)/2
    out=[]
    while start<end:
        nxt=min(end,start*growth)
        if color==1:
            v=(nxt/b+start/a)/2
            out.append(((nxt,v),(start,v)))
        else:
            u=(a*nxt+b*start)/2
            out.append(((u,nxt),(u,start)))
        start=nxt
    return out


if __name__=="__main__":
    assert shell_point(1,2,1,2)==((2,2),F(1,2))
    assert shell_point(1,2,3,2)==((2,3),F(1,2))
    assert shell_point(1,2,5,2)==((F(5,2),5),F(1,2))
    assert observation_cut(1,2,3,2)==(3,2,F(1,2))
    assert shell_point(1,1,1,2)==((2,2),F(1,2))
    try:
        inverse_queries(1,1,1,1,2)
    except ValueError:
        pass
    else:
        raise AssertionError("false inversion at collapse")
    print("A206: exact tilted shells, cumulative cuts and collapse test pass")

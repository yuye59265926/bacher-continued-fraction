"""Rational station-bag relay certificates plus exact line probes.

A bag is (center, Euclidean radius, mass LOWER bound certified externally).
A path is (endpoint x, tuple of bag indices, endpoint y, probability).
bag_bound validates pairwise disjoint balls, total path flow and capacities;
uses l1 center distances as upper bounds for Euclidean costs. It does not
integrate an unknown reference density or optimize the path data.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import combinations


@dataclass(frozen=True)
class BagResult:
    largest_t: F
    slope_upper: F
    at_t_upper: F
    loads: tuple


def bag_bound(bags,paths,t,p=2):
    if int(p)!=p or p<1:
        raise ValueError("exact rational version needs integer p>=1")
    p=int(p)
    t=F(t)
    if not 0<t<=1:
        raise ValueError("need 0<t<=1")
    X=tuple((tuple(F(v) for v in z),F(r),F(m)) for z,r,m in bags)
    if any(r<0 or not 0<m<=1 for z,r,m in X) or sum(m for z,r,m in X)>1:
        raise ValueError("invalid radius or mass lower bounds")
    P=tuple((tuple(F(v) for v in a),tuple(I),tuple(F(v) for v in b),F(w))
            for a,I,b,w in paths)
    if not P or any(w<0 for a,I,b,w in P) or sum(w for a,I,b,w in P)!=1:
        raise ValueError("paths must carry total nonnegative mass 1")
    d=len(P[0][0])
    if not d or any(len(z)!=d for z,r,m in X) or any(len(a)!=d or len(b)!=d for a,I,b,w in P):
        raise ValueError("inconsistent dimension")
    for (a,r,u),(b,s,v) in combinations(X,2):
        if sum((x-y)**2 for x,y in zip(a,b))<=(r+s)**2:
            raise ValueError("bag balls must be strictly disjoint")
    loads=[F(0)]*len(X)
    slope=F(0)
    for a,J,b,w in P:
        if (len(set(J))!=len(J) or any(type(i)!=int or not 0<=i<len(X) for i in J)):
            raise ValueError("every path must use valid distinct stations")
        way=((a,F(0)),)+tuple((X[i][0],X[i][1]) for i in J)+((b,F(0)),)
        for (u,r),(v,s) in zip(way,way[1:]):
            slope+=w*(sum(abs(x-y) for x,y in zip(u,v))+r+s)**p
        for j in J:
            loads[j]+=w
    maxt=min((m/(m+w) for (z,r,m),w in zip(X,loads) if w),default=F(1))
    if t>maxt:
        raise ValueError("some bag has inadequate certified mass")
    return BagResult(maxt,slope,t*slope,tuple(loads))


def uniform_interval(t,p=2):
    """Exact Wp**p: uniform [0,1] base, impulses at 0 and 1."""
    t=F(t)
    if not 0<=t<=1 or int(p)!=p or p<1:
        raise ValueError("need 0<=t<=1 and integral p>=1")
    p=int(p)
    if t<=F(1,2):
        return (t/(1-t))**p*(1-F(2*p,p+1)*t)
    return 2*t-1+2*(1-t)/(p+1)


def two_intervals(t,p=2):
    """Exact Wp**p for equal uniform [0,1]/[2,3] base, endpoint impulses."""
    t=F(t)
    if not 0<=t<=F(1,3) or int(p)!=p or p<1:
        raise ValueError("formula is for t<=1/3 and integral p>=1")
    p=int(p)
    h=2*t/(1-t)
    return t*(1+h)**p+(1-3*t+2*t/(p+1))*h**p


def bottleneck_lower(t,a,b,mass_upper,p=2):
    """Endpoint impulses straddle [a,b]; mass_upper bounds pi((a,b))."""
    t,a,b,v=map(F,(t,a,b,mass_upper))
    if not (0<=t<=1 and b>a and 0<=v<=1) or int(p)!=p or p<1:
        raise ValueError("invalid t, interval, mass bound or exponent")
    return max(0,t-(1-t)*v)*(b-a)**int(p)


if __name__=="__main__":
    t=F(1,100)
    print("continuous-line cost/t, p=2:",uniform_interval(t)/t)
    print("two-components cost/t, p=2:",two_intervals(t)/t)

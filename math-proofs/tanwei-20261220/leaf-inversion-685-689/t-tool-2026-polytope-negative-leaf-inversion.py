"""A209: rational roofs and actual negative-leaf kernels of #686.

A is a finite point list in the standard nonnegative 3-simplex and must
include 0,e_x,e_y (possibly supplied as redundant generators). Curvature
lists are finite positive-axis atoms when used in integrated helpers.
Ranks of point Hessians do not determine these Borel kernels.
"""
from fractions import Fraction as F
from collections import defaultdict
from itertools import combinations,product


def points(A):
    A=[tuple(map(F,p)) for p in A]
    if any(len(p)!=3 or min(p)<0 or sum(p)>1 for p in A):
        raise ValueError("points must lie in the nonnegative standard simplex")
    if not all(q in A for q in ((0,0,0),(1,0,0),(0,1,0))):
        raise ValueError("supply 0, e_x and e_y")
    return A


def roof_parameters(A):
    A=points(A)
    c0=max(z for x,y,z in A if not x)
    c=max(z for x,y,z in A)
    beta=min(x for x,y,z in A if x)
    beta_y=min(y for x,y,z in A if y)
    return dict(floor_z=c0,ceiling_z=c,K=2/min(beta,beta_y))


def lines(A,t,r):
    A=points(A)
    t,r=F(t),F(r)
    if min(t,r)<0:
        raise ValueError("positive-orthant slice required")
    return [(x,y*t+z*r) for x,y,z in A]


def floor_ceiling(A,t,r):
    L=lines(A,t,r)
    return max(b for a,b in L if not a),max(b for a,b in L)


def neg_inverse(A,t,r,q):
    """Return genuine x<0 crossing, right derivative and finite flat anchor."""
    L=lines(A,t,r)
    q=F(q)
    low,high=max(b for a,b in L if not a),max(b for a,b in L)
    if not low<q<high:
        raise ValueError("q must be strictly inside the actual negative roof band")
    x=min((q-b)/a for a,b in L if a)
    right=max(a for a,b in L if a*x+b==q)
    return x,right,-roof_parameters(A)["K"]*(F(t)+F(r))


def negative_atoms(A,s,t,r):
    """True H3 atoms on x<0 for one threshold triple; keys are x coordinates."""
    s=F(s)
    if s<0:
        raise ValueError("nonnegative thresholds required")
    L=[(F(0),F(0))]+[(a,b-s) for a,b in lines(A,t,r)]
    X={(d-b)/(a-c) for (a,b),(c,d) in combinations(L,2) if a!=c}
    out={}
    for x in sorted(x for x in X if x<0):
        h=max(a*x+b for a,b in L)
        slopes=[a for a,b in L if a*x+b==h]
        if min(slopes)<max(slopes):
            out[x]=(max(slopes)-min(slopes))/6
    return out


def negative_pushforward(A,first,second,third):
    """Physical negative-branch mass for finite true threshold atoms."""
    V=[[(F(t),F(w)) for t,w in M] for M in (first,second,third)]
    if any(t<0 or w<0 for M in V for t,w in M):
        raise ValueError("nonnegative thresholds and weights required")
    out=defaultdict(F)
    for (s,a),(t,b),(r,c) in product(*V):
        for x,w in negative_atoms(A,s,t,r).items():
            if a*b*c:
                out[(x,t,r)]+=a*b*c*w
    return dict(sorted(out.items()))


if __name__=="__main__":
    A=((0,0,0),(1,0,0),(0,1,0),(0,0,F(1,4)),
       (F(1,2),0,F(1,2)),(F(1,8),0,F(3,8)))
    assert floor_ceiling(A,F(1,8),1)==(F(1,4),F(1,2))
    assert neg_inverse(A,F(1,8),1,F(1,3))[:2]==(F(-1,3),F(1,2))
    assert len(negative_atoms(A,F(1,8),F(1,8),1))==2
    print("A209: multi-vertex switch and right-hand true slope controls pass")

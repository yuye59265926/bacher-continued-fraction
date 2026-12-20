"""A208: rational split-atom kernel and inert off-axis slope certificates.

split_atoms is exact for the three real slots in #685 (one axial hinge
and one mixed x,z slope). normalized_observation_window filters the new
negative-x branch. row_envelope_witness assumes a normalized max-product
closed path matrix, including zeros for unreachable pairs.
"""
from fractions import Fraction as F
from collections import defaultdict
from itertools import product


def split_atoms(theta,s,t,r):
    theta,s,t,r=map(F,(theta,s,t,r))
    if not 0<theta<1 or min(s,t,r)<0:
        raise ValueError("require 0<theta<1 and nonnegative thresholds")
    m=max(s,t)
    v=max(m,r)
    u=(m-(1-theta)*v)/theta
    ans=defaultdict(F)
    ans[(v,v,r)]+=(1-theta)/6
    ans[(u,max(t,u),r)]+=theta/6
    return dict(sorted(ans.items()))



def symmetric_split_atoms(theta,s,t,r):
    """Same extra slope placed in BOTH blocked slots: split yet max-only."""
    theta,s,t,r=map(F,(theta,s,t,r))
    if not 0<theta<1 or min(s,t,r)<0:
        raise ValueError("require 0<theta<1 and nonnegative thresholds")
    m=max(s,t)
    v=max(m,r)
    u=(m-(1-theta)*v)/theta
    ans=defaultdict(F)
    ans[(v,v,r)]+=(1-theta)/6
    ans[(u,m,r)]+=theta/6
    return dict(sorted(ans.items()))


def atomic_pushforward(theta,first,second,third):
    ans=defaultdict(F)
    A,B,C=([tuple(map(F,p)) for p in m] for m in (first,second,third))
    if any(t<0 or w<0 for M in (A,B,C) for t,w in M):
        raise ValueError("nonnegative levels and masses required")
    for ((s,a),(t,b),(r,c)) in product(A,B,C):
        for x,w in split_atoms(theta,s,t,r).items():
            if a*b*c:
                ans[x]+=w*a*b*c
    return dict(sorted(ans.items()))


def normalized_observation_window(theta,point,max_level,max_t,lo,hi):
    """Negative branch rectangle; interval in r is (lo,hi]."""
    theta,upper,v,lo,hi=map(F,(theta,max_level,max_t,lo,hi))
    if not 0<theta<1 or not 0<v<=upper<(1-theta)*lo or not lo<hi:
        raise ValueError("invalid genuine negative branch test window")
    x,y,z=map(F,point)
    return x<0 and 0<y<=v and lo<z<=hi and 0<theta*x+(1-theta)*z<=upper


def row_envelope_witness(C,i,p):
    """None if inert row envelope; else a normalized feasible x with p.x>x_i."""
    C=[tuple(map(F,row)) for row in C]
    p=tuple(map(F,p))
    n=len(C)
    if not n or i not in range(n) or len(p)!=n or min(p)<0:
        raise ValueError("invalid row or nonnegative candidate")
    if any(len(row)!=n or min(row)<0 or max(row)>1 for row in C):
        raise ValueError("normalized closed path matrix required")
    if any(C[j][j]!=1 for j in range(n)) or any(
       C[j][k]*C[k][l]>C[j][l] for j,k,l in product(range(n),repeat=3)):
        raise ValueError("normalized closed path matrix required")
    q=next((j for j in range(n) if not C[i][j] and p[j]),None)
    if q is None:
        if sum(p[j]/C[i][j] for j in range(n) if C[i][j])<=1:
            return None
        tau=[1/c if c else F(0) for c in C[i]]
    else:
        tau=[F(0)]*n
        tau[i]=F(1)
        tau[q]=2/p[q]
    x=tuple(max(c*t for c,t in zip(row,tau)) for row in C)
    if sum(a*b for a,b in zip(p,x))<=x[i]:
        raise AssertionError("not a witness")
    return x


if __name__=="__main__":
    assert split_atoms(F(1,2),1,1,4)=={(F(-2),F(1),F(4)):F(1,12),
                                        (F(4),F(4),F(4)):F(1,12)}
    assert split_atoms(F(1,2),1,2,1)=={(F(2),F(2),F(1)):F(1,6)}
    assert row_envelope_witness(((1,1),(1,1)),0,(F(1,2),F(1,2))) is None
    X=row_envelope_witness(((1,0),(0,1)),0,(F(1,2),F(1,2)))
    assert X is not None and X[1]>X[0]
    print("A208: true split, merge and strict/non-strict envelope controls pass")

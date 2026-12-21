"""A282. Path heat-return sensitivity and exact rational finite-graph enclosures.

All conductances and masses are positive; times nonnegative. Inputs are
converted to Fraction. On paths the changed edge is increased by delta>0.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from math import factorial
from functools import reduce
from operator import mul


def poisson(n,K):
    """Partial sum bounds of exp(n) from positive Taylor series."""
    n=F(n)
    if n<0 or K<0 or n>=K+2:
        raise ValueError("require x>=0 and K+2>x")
    a=[F(1)]
    for j in range(1,K+1):
        a.append(a[-1]*n/j)
    tail=a[-1]*n/(K+1)/(1-n/(K+2))
    return tuple(a),tail


@dataclass(frozen=True)
class PathBound:
    horizon: F
    leading: F
    exponent: F

    def rational_enclosure(self,K=None):
        """Bounds signal from below and above, with rigorous exp(-x) lower."""
        x=self.exponent
        if K is None:
            K=int(x)+30
        a,z=poisson(x,K)
        return self.leading/(sum(a)+z),self.leading


def path_bound(weights,index,time,delta,masses=None):
    """Endpoint return-drop certificate (near endpoint is vertex zero)."""
    w=tuple(map(F,weights))
    m=(F(1),)*(len(w)+1) if masses is None else tuple(map(F,masses))
    if not w or len(m)!=len(w)+1 or min(w)<=0 or min(m)<=0 or not 0<=index<len(w):
        raise ValueError("invalid path, masses or edge index")
    t,delta=F(time),F(delta)
    if delta<=0 or t<0:
        raise ValueError("require delta>0 and t>=0")
    L=max((q+(delta if j==index else 0))*(1/m[j]+1/m[j+1])
          for j,q in enumerate(w))
    prod=reduce(mul,(w[j]/m[j+1] for j in range(index)),F(1))
    a=delta*prod*prod*t**(2*index+1)/(m[0]*factorial(2*index+1))
    return PathBound(t,a,L*t)


def return_interval(n,edges,root,time,masses=None,K=None):
    """Exact rational enclosure of the root heat return on any weighted graph.

    Edges are (u,v,conductance). No monotonicity assumed on a general graph.
    """
    m=(F(1),)*n if masses is None else tuple(map(F,masses))
    if n<1 or not 0<=root<n or len(m)!=n or min(m)<=0:
        raise ValueError("invalid graph root or masses")
    E=tuple((i,j,F(w)) for i,j,w in edges)
    if any(not 0<=i<n or not 0<=j<n or i==j or w<=0 for i,j,w in E):
        raise ValueError("invalid edge or weight")
    T=F(time)
    if T<0:
        raise ValueError("invalid time")
    deg=[F(0)]*n
    R=[]
    for i,j,w in E:
        p,q=w/m[i],w/m[j]
        deg[i]+=p
        deg[j]+=q
        R.append((i,j,p,q))
    L=max(deg)
    if not L or not T:
        return F(1),F(1)
    x=L*T
    if K is None:
        K=2*int(x)+28
    a,tail=poisson(x,K)
    u=[F(i==root) for i in range(n)]
    B=F(1)
    for v in a[1:]:
        H=[(1-deg[i]/L)*u[i] for i in range(n)]
        for i,j,p,q in R:
            H[i]+=p/L*u[j]
            H[j]+=q/L*u[i]
        u=H
        B+=v*u[root]
    A=sum(a)
    return B/(A+tail),min(F(1),(B+tail)/A)


def delta_interval(a,b):
    """Rigorous interval of first scalar minus second."""
    return a[0]-b[1],a[1]-b[0]


def star_sign_flip(K=60):
    """Compare endpoint 0 returns before and after doubling edge (1,2).

    Differences are new minus old. First negative, then positive.
    """
    E=lambda w:((0,1,1),(1,2,w),(1,3,F(1,4)))
    return tuple(delta_interval(return_interval(4,E(2),0,t,K=K),
                                return_interval(4,E(1),0,t,K=K))
                 for t in (1,7))

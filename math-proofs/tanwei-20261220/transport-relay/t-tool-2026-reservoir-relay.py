"""Exact finite relay transport and same-support local W2 conditioning.

A shared reservoir of size (1-t) pi at fixed sites supports paths.
Input laws are finite arrays (point, rational mass), cost is rational
nonnegative with zero self-cost. relay_mixture returns the unscaled
physical transport cost, including when finite capacities bind.
local_weight_best uses squared Euclidean cost; tiny fixed arrangements.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from functools import reduce
from itertools import combinations
from math import gcd,lcm


def sqdist(x,y):
    if len(x)!=len(y):
        raise ValueError("different point dimensions")
    return sum(((F(a)-F(b))**2 for a,b in zip(x,y)),F(0))


def canon(law):
    T={}
    for x,w in law:
        x=tuple(F(v) for v in x)
        w=F(w)
        if w<0:
            raise ValueError("negative law mass")
        if w:
            T[x]=T.get(x,F(0))+w
    if sum(T.values())!=1:
        raise ValueError("law must have unit mass")
    return tuple(sorted(T.items()))


class Flow:
    def __init__(self,n):
        self.G=[[] for _ in range(n)]

    def arc(self,i,j,cap,cost):
        cap,cost=F(cap),F(cost)
        if cap<0 or cost<0:
            raise ValueError("initial capacities and costs must be nonnegative")
        if cap:
            self.G[i].append([j,cap,cost,len(self.G[j])])
            self.G[j].append([i,F(0),-cost,len(self.G[i])-1])

    def run(self,source,target,M):
        G=self.G
        total=F(0)
        N=len(G)
        while M>0:
            d=[None]*N
            P=[None]*N
            d[source]=F(0)
            for _ in range(N-1):
                changed=False
                for i,D in enumerate(G):
                    if d[i] is None:continue
                    for k,(j,c,l,r) in enumerate(D):
                        if not c:continue
                        b=d[i]+l
                        if d[j] is None or b<d[j]:
                            d[j]=b
                            P[j]=(i,k)
                            changed=True
                if not changed:break
            if d[target] is None:
                raise ValueError("a transport cut blocks the requested mass")
            q=M
            j=target
            walked=[]
            while j!=source:
                i,k=P[j]
                assert j not in walked
                walked.append(j)
                q=min(q,G[i][k][1])
                j=i
            j=target
            while j!=source:
                i,k=P[j]
                to,cap,w,r=G[i][k]
                G[i][k][1]-=q
                G[j][r][1]+=q
                j=i
            total+=q*d[target]
            M-=q
        return total


def transport_cost(w,z,M):
    """Finite rational transportation cost. w,z are nonnegative equal masses."""
    w,z=tuple(F(x) for x in w),tuple(F(x) for x in z)
    W=sum(w)
    if W!=sum(z) or min(w+z,default=0)<0:
        raise ValueError("transport masses do not match")
    r,s=len(w),len(z)
    q=Flow(r+s+2)
    source,target=r+s,r+s+1
    for i,a in enumerate(w):
        q.arc(source,i,a,0)
    for j,b in enumerate(z):
        q.arc(r+j,target,b,0)
    for i in range(r):
        for j in range(s):
            if w[i] and z[j]:
                q.arc(i,r+j,W,M[i][j])
    return q.run(source,target,W)


def direct(mu,nu,cost=sqdist):
    X,Y=canon(mu),canon(nu)
    return transport_cost([w for x,w in X],[w for y,w in Y],
                          [[cost(x,y) for y,w in Y] for x,u in X])


def relay_mixture(base,mu,nu,t,cost=sqdist):
    """W_c((1-t)base+t*mu, (1-t)base+t*nu) through finite path capacities."""
    t=F(t)
    if not 0<t<=1:
        raise ValueError("need 0<t<=1")
    P,X,Y=canon(base),canon(mu),canon(nu)
    for s,w in P:
        if cost(s,s)!=0:
            raise ValueError("reservoir self-cost must be zero")
    r,s,k=len(X),len(Y),len(P)
    # [origins, targets, reservoir-in, reservoir-out, super-source, sink]
    pi,po=r+s,r+s+k
    source,target=po+k,po+k+1
    F0=Flow(target+1)
    for i,(x,w) in enumerate(X):
        F0.arc(source,i,w,0)
        for j,(y,v) in enumerate(Y):
            F0.arc(i,r+j,1,cost(x,y))
        for a,(p,v) in enumerate(P):
            F0.arc(i,pi+a,1,cost(x,p))
    for j,(y,w) in enumerate(Y):
        F0.arc(r+j,target,w,0)
    for i,(p,w) in enumerate(P):
        F0.arc(pi+i,po+i,min(F(1),(1-t)*w/t),0)
        for j,(y,v) in enumerate(Y):
            F0.arc(po+i,r+j,1,cost(p,y))
        for j,(q,v) in enumerate(P):
            if i!=j:
                F0.arc(po+i,pi+j,1,cost(p,q))
    return t*F0.run(source,target,F(1))


def mix(base,data,t):
    t=F(t)
    return canon([(x,(1-t)*w) for x,w in base]+[(x,t*w) for x,w in data])


def shortest_table(S,cost=sqdist):
    D=[[F(cost(x,y)) for y in S] for x in S]
    for k in range(len(S)):
        for i in range(len(S)):
            for j in range(len(S)):
                D[i][j]=min(D[i][j],D[i][k]+D[k][j])
    return tuple(map(tuple,D))


def effective(x,y,S,D,cost=sqdist):
    ans=F(cost(x,y))
    for i,a in enumerate(S):
        for j,b in enumerate(S):
            ans=min(ans,cost(x,a)+D[i][j]+cost(b,y))
    return ans


def cumulative_rows(sites,axes,exponent=2):
    C=[]
    W=[]
    for a in axes:
        v=[sum(x*y for x,y in zip(a,s)) for s in sites]
        T=sorted(set(v))
        for s,t in zip(T,T[1:]):
            row=tuple(int(x<=s)-int(v[-1]<=s) for x in v[:-1])
            C.append(row)
            W.append((t-s)**exponent)
    return tuple(C),tuple(W)


def corank_one(A,d):
    rows=[list(a) for a in A]
    rr=0
    piv=[]
    for k in range(d):
        j=next((i for i in range(rr,len(rows)) if rows[i][k]),None)
        if j is None:
            continue
        rows[rr],rows[j]=rows[j],rows[rr]
        v=rows[rr][k]
        for i in range(rr+1,len(rows)):
            u=rows[i][k]
            if u:
                z=[v*x-u*y for x,y in zip(rows[i],rows[rr])]
                g=reduce(gcd,z)
                if g:
                    z=[x//g for x in z]
                rows[i]=z
        piv.append(k)
        rr+=1
    if len(piv)!=d-1:
        return None
    j=next(i for i in range(d) if i not in piv)
    x=[F(0)]*d
    x[j]=F(1)
    for r,k in reversed(list(enumerate(piv))):
        x[k]=-sum((a*b for a,b in zip(rows[r][k+1:],x[k+1:])),F(0))/rows[r][k]
    N=lcm(*(z.denominator for z in x))
    X=tuple(int(N*z) for z in x)
    if next(q for q in X if q)<0:
        X=tuple(-z for z in X)
    return X


@dataclass(frozen=True)
class Local:
    squared_constant: F
    direction: tuple
    primal_slope: F
    projection_slope: F
    rays: int


def local_weight_best(sites,axes):
    S=tuple(tuple(F(x) for x in a) for a in sites)
    A=tuple(tuple(F(x) for x in a) for a in axes)
    n=len(S)
    if not 2<=n<=12 or len(set(S))!=n:
        raise ValueError("need 2..12 distinct sites")
    if any(len(s)!=len(S[0]) for s in S+A):
        raise ValueError("dimension mismatch")
    H,W=cumulative_rows(S,A)
    if len(H)<n-1:
        raise ValueError("the projected mass operator is not injective")
    R=set()
    for K in combinations(range(len(H)),n-2):
        v=corank_one((H[i] for i in K),n-1)
        if v is not None:
            R.add(v)
    if not R:
        raise ValueError("rank too small")
    D=shortest_table(S)
    B=None
    for v in sorted(R):
        l=sum(w*abs(sum(c*x for c,x in zip(h,v)))for w,h in zip(W,H))
        if not l:
            raise ValueError("the projected mass operator is not injective")
        u=v+(-sum(v),)
        P,Q=[i for i,w in enumerate(u) if w>0],[i for i,w in enumerate(u) if w<0]
        r=transport_cost([u[i] for i in P],[-u[i] for i in Q],
                         [[D[i][j] for j in Q] for i in P])
        if B is None or r*B.projection_slope>B.primal_slope*l:
            B=Local(r/l,u,r,l,len(R))
    return B


if __name__=="__main__":
    R=((0,9),(0,12),(1,10),(1,12),(3,9),(3,10),
       (5,1),(5,2),(6,0),(6,1),(9,0),(9,2))
    print(local_weight_best(R,((1,0),(0,1),(1,1))))

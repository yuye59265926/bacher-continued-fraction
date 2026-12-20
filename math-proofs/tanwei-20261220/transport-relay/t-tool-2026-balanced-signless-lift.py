"""Exact signed cuts for normalized incidence, plus a three-view snap.

balanced_condition(n,edges) uses sign-nested layers for the exact
zero-total-mass l1 inverse ratio of the *unsigned* edge incidence.
Edges may repeat, no loops; small n<=12. No spectral or floating solver.

three_snap_certificate(X,Y,Z) certifies support snapping for actual
scalar axes x,y,x+y. Returns a deterministic rational multiplier in
Euclidean ground distance versus max row-to-support residual.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from collections import Counter
from itertools import product


def submasks(T):
    q=T
    while True:
        yield q
        if q==0:
            break
        q=(q-1)&T


@dataclass(frozen=True)
class Condition:
    unnormalized: F
    one_balanced_cut: F
    normalized: F
    layers: tuple
    witness: tuple


def balanced_condition(n,edges):
    if not 2<=n<=12:
        raise ValueError("exact enumeration supports 2<=n<=12")
    edges=tuple(tuple(sorted(e)) for e in edges)
    if any(len(e)!=2 or e[0]<0 or e[1]>=n or e[0]==e[1] for e in edges):
        raise ValueError("bad edge")
    M=(1<<n)-1
    J=[Counter() for _ in range(n)]
    for a,b in edges:
        J[a][b]+=1
        J[b][a]+=1
    A=[]
    for c in J:
        A.append(tuple(sum(1<<j for j,v in c.items() if v>h)
                       for h in range(max(c.values(),default=0))))
    inn=[0]*(M+1)
    deg=[0]*(M+1)
    sizes=[0]*(M+1)
    ds=[sum(c.values()) for c in J]
    for u in range(1,M+1):
        l=u&-u
        v=l.bit_length()-1
        r=u^l
        inn[u]=inn[r]+sum((r&w).bit_count() for w in A[v])
        deg[u]=deg[r]+ds[v]
        sizes[u]=sizes[r]+1

    def cuts():
        for u in range(1,M+1):
            l=u&-u
            for p in submasks(u^l):
                yield p|l,u^(p|l)

    def size(p,q):
        return sizes[p|q]

    def imbalance(p,q):
        return sizes[p]-sizes[q]

    def cost(p,q):
        u=p|q
        return deg[u]-2*inn[u]+2*(inn[p]+inn[q])

    small=(len(edges)*2+1,1)
    best=small
    layer=()
    for p,q in cuts():
        c=cost(p,q)
        s=size(p,q)
        if c*small[1]<small[0]*s:
            small=(c,s)
        if sizes[p]==sizes[q] and c*best[1]<best[0]*s:
            best=(c,s)
            layer=((p,q,1),)
    un=F(*small)
    balanced=F(*best)
    if un<balanced:
        def refine(p,q,r,s):
            nonlocal best,layer
            d,e=imbalance(p,q),imbalance(r,s)
            if d*e>=0:
                return
            w,v=abs(e),abs(d)
            C=w*cost(p,q)+v*cost(r,s)
            Z=w*size(p,q)+v*size(r,s)
            if C*best[1]<best[0]*Z:
                best=(C,Z)
                layer=((p,q,w),(r,s,v))

        for p,q in cuts():
            if cost(p,q)*best[1]>=best[0]*size(p,q):
                continue
            # If this strictly improving candidate is outer layer.
            for a in submasks(p|q):
                if a:
                    refine(p,q,p&a,q&a)
            # If it is inner layer.
            r=M^(p|q)
            for a in submasks(r):
                for b in submasks(r^a):
                    refine(p,q,p|a,q|b)
            if F(*best)==un:
                break

    def sg(p,q,i):
        return int(bool(p&(1<<i)))-int(bool(q&(1<<i)))

    u=tuple(sum(w*sg(p,q,i) for p,q,w in layer) for i in range(n))
    assert sum(u)==0 and any(u)
    assert F(sum(abs(u[i]+u[j])for i,j in edges),sum(map(abs,u)))==F(*best)
    return Condition(un,balanced,F(*best),layer,u)


def degree_two_graph(sites,axes):
    Y=tuple(tuple(F(q) for q in x) for x in sites)
    if not Y or len(set(Y))!=len(Y):
        raise ValueError("need distinct physical sites")
    E=[]
    for a in axes:
        a=tuple(F(v) for v in a)
        if any(len(x)!=len(a) for x in Y):
            raise ValueError("axis dimension mismatch")
        groups={}
        for i,x in enumerate(Y):
            key=sum(a0*x0 for a0,x0 in zip(a,x))
            groups.setdefault(key,[]).append(i)
        if any(len(t)!=2 for t in groups.values()):
            raise ValueError("every actual level must be a two-site fiber")
        E.extend(tuple(t) for t in groups.values())
    return tuple(E)


def snap_cells(X,Y,Z):
    X,Y,Z=(tuple(sorted({F(q) for q in r})) for r in (X,Y,Z))
    if min(map(len,(X,Y,Z)))<1:
        raise ValueError("nonempty scalar supports required")
    S=tuple((x,y) for x,y in product(X,Y) if x+y in Z)
    if not S:
        raise ValueError("no common physical site")
    return X,Y,Z,S


def maxnorm(x,y):
    return max(abs(x[0]-y[0]),abs(x[1]-y[1]))


def three_snap_certificate(X,Y,Z):
    R=snap_cells(X,Y,Z)
    X,Y,Z,S=R
    Q=F(0)
    W=None
    for a,b in product(X,Y):
        if (a,b) in S:continue
        d=min(maxnorm((a,b),s) for s in S)
        e=min(abs(a+b-c) for c in Z)
        v=3*d/e
        if v>Q:
            Q=v
            W=(a,b,d,e)
    return Q,F(3,2)*(1+Q),W


def _mismatch(t,s):
    x,y,z=t
    return int(s[0]!=x)+int(s[1]!=y)+int(sum(s)!=z)


def _snap_choice(t,S):
    return min(S,key=lambda s:(maxnorm(t[:2],s),_mismatch(t,s)))


def three_snap_mismatch_p2(X,Y,Z):
    """Exact H=sum of altered levels divided by squared off-plane distance."""
    X,Y,Z,S=snap_cells(X,Y,Z)
    H=F(0)
    W=None
    for b in product(X,Y,Z):
        δ=b[0]+b[1]-b[2]
        if not δ:
            continue
        s=_snap_choice(b,S)
        h=F(3*_mismatch(b,s),δ*δ)
        if h>H:
            H,W=h,(b,s)
    return H,W


def three_snap(point,X,Y,Z):
    X,Y,Z,S=snap_cells(X,Y,Z)
    x,y=map(F,point)
    a=min(X,key=lambda t:abs(t-x))
    b=min(Y,key=lambda t:abs(t-y))
    c=min(Z,key=lambda t:abs(t-x-y))
    z=_snap_choice((a,b,c),S)
    R=max(abs(a-x),abs(b-y),abs(c-x-y))
    return z,R


if __name__=="__main__":
    X=(0,1,3,5,6,9)
    Y=(0,1,2,9,10,12)
    Z=(6,7,9,11,12,13)
    S=snap_cells(X,Y,Z)[-1]
    print("three-view snap bound",three_snap_certificate(X,Y,Z))
    print("mass repair",balanced_condition(len(S),degree_two_graph(S,((1,0),(0,1),(1,1)))))

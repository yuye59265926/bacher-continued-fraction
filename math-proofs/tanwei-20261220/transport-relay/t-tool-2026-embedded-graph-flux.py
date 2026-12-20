"""Rational network solver for ambient W2 mixture slopes on embedded graphs.

Electrical vertex solver: edges (tail,head,resistance), None means deleted
infinite-resistance edge. edge_moments takes constant-density pieces and
atomic signed sources along an oriented unit-speed edge (finite R only).
geometry/embeddedness and the continuum slope are proved separately.
"""
from dataclasses import dataclass
from fractions import Fraction as F


def solve(A,b):
    n=len(b)
    T=[list(a)+[x]for a,x in zip(A,b)]
    for j in range(n):
        i=next((i for i in range(j,n)if T[i][j]),None)
        if i is None:
            raise ArithmeticError("singular grounded system")
        T[j],T[i]=T[i],T[j]
        a=T[j][j]
        T[j]=[x/a for x in T[j]]
        for i in range(n):
            if i!=j and T[i][j]:
                a=T[i][j]
                T[i]=[u-a*v for u,v in zip(T[i],T[j])]
    return tuple(row[-1] for row in T)


@dataclass(frozen=True)
class Network:
    energy: F | None
    currents: tuple
    potential: tuple
    bad_components: tuple


def electrical(vertices,edges,demand):
    if type(vertices)!=int or vertices<1:
        raise ValueError("need a positive integer vertex count")
    n=vertices
    B=tuple(F(x) for x in demand)
    if len(B)!=n:
        raise ValueError("need one signed source per vertex")
    E=tuple((a,b,None if r is None else F(r)) for a,b,r in edges)
    A=[[F(0)]*n for _ in range(n)]
    nbr=[set() for _ in range(n)]
    for a,b,r in E:
        if min(a,b)<0 or max(a,b)>=n or (r is not None and r<=0):
            raise ValueError("invalid endpoint or resistance")
        if r is not None and a!=b:
            A[a][a]+=1/r
            A[b][b]+=1/r
            A[a][b]-=1/r
            A[b][a]-=1/r
            nbr[a].add(b)
            nbr[b].add(a)
    unseen=set(range(n))
    bad=[]
    P=[F(0)]*n
    while unseen:
        v=min(unseen)
        C={v}
        U=[v]
        unseen.remove(v)
        while U:
            for w in nbr[U.pop()]:
                if w in unseen:
                    unseen.remove(w)
                    C.add(w)
                    U.append(w)
        if sum(B[j] for j in C)!=0:
            bad.append(tuple(sorted(C)))
            continue
        C=sorted(C)
        Q=C[:-1]
        z=solve([[A[i][j] for j in Q]for i in Q],[B[i]for i in Q])
        for i,v in zip(Q,z):
            P[i]=v
    if bad:
        return Network(None,(),(),tuple(bad))
    J=tuple(F(0) if r is None else (P[a]-P[b])/r for a,b,r in E)
    energy=sum((r*j*j for (a,b,r),j in zip(E,J) if r is not None),F(0))
    assert energy==sum(a*b for a,b in zip(P,B))
    return Network(energy,J,tuple(P),())


@dataclass(frozen=True)
class Edge:
    resistance: F
    first: F
    second: F
    source: F


def edge_moments(length,segments,sources):
    """segments are contiguous (lo,hi,density); atomic sources strictly inside."""
    L=F(length)
    S=tuple(tuple(map(F,s)) for s in segments)
    A={}
    for x,q in sources:
        x,q=F(x),F(q)
        if not 0<x<L:
            raise ValueError("endpoint sources belong to vertex data")
        A[x]=A.get(x,F(0))+q
    if (not S or S[0][0]!=0 or S[-1][1]!=L or
        any(a>=b or f<=0 for a,b,f in S) or
        any(a[1]!=b[0] for a,b in zip(S,S[1:]))):
        raise ValueError("need contiguous positive piecewise constant density")
    cuts=sorted(set(A)|{x for a,b,f in S for x in (a,b)})
    R=K=C=q=F(0)
    for a,b in zip(cuts,cuts[1:]):
        q+=A.get(a,F(0))
        f=next(v for l,r,v in S if l<=a<r)
        v=(b-a)/f
        R+=v
        K+=v*q
        C+=v*q*q
    return Edge(R,K,C,q)


@dataclass(frozen=True)
class EdgeNetwork:
    energy: F | None
    entrances: tuple
    exits: tuple
    bad_components: tuple


def quadratic_edges(vertices,edges,vertex_sources):
    """edges=(tail,head,Edge); finite-R interior sources supported."""
    E=tuple(edges)
    B=list(map(F,vertex_sources))
    if len(B)!=vertices:
        raise ValueError("need one signed source per vertex")
    J0=[]
    C=F(0)
    for a,b,w in E:
        if w.resistance<=0:
            raise ValueError("positive finite edge resistance required")
        m=w.first/w.resistance
        B[b]+=w.source
        B[a]+=m
        B[b]-=m
        C+=w.second-w.first*m
        J0.append(m)
    if sum(B)!=0:
        raise ValueError("total signed source must be zero")
    N=electrical(vertices,[(a,b,w.resistance)for a,b,w in E],B)
    if N.energy is None:
        return EdgeNetwork(None,(),(),N.bad_components)
    U=tuple(j-m for j,m in zip(N.currents,J0))
    return EdgeNetwork(N.energy+C,U,tuple(j+w.source for j,(a,b,w)in zip(U,E)),())


def tree_power(vertices,edges,vertex_sources,p=2):
    """Tree, constant edge current: edge weights are R_phi = integral f**(1-p)."""
    if int(p)!=p or p<2:
        raise ValueError("exact rational version needs integer p>=2")
    p=int(p)
    E=tuple(edges)
    B=list(map(F,vertex_sources))
    if len(B)!=vertices or len(E)!=vertices-1 or sum(B):
        raise ValueError("need a finite tree and zero-total vertex sources")
    nbr=[[]for _ in range(vertices)]
    for i,(a,b,r) in enumerate(E):
        if a==b or (r is not None and r<=0):
            raise ValueError("invalid tree edge")
        nbr[a].append((b,i))
        nbr[b].append((a,i))
    trail=[0]
    parent={0:(None,None)}
    for v in trail:
        for u,e in nbr[v]:
            if u not in parent:
                parent[u]=(v,e)
                trail.append(u)
    if len(trail)!=vertices:
        raise ValueError("disconnected tree")
    J=[F(0)]*len(E)
    for v in reversed(trail[1:]):
        u,e=parent[v]
        J[e]=B[v] if E[e][0]==v else -B[v]
        B[u]+=B[v]
    if any(j and r is None for (a,b,r),j in zip(E,J)):
        return None,tuple(J)
    return sum((F(r)*abs(j)**p for (a,b,r),j in zip(E,J) if r is not None),F(0)),tuple(J)


if __name__=="__main__":
    print(electrical(4,((0,1,4),(1,2,4),(2,3,4),(3,0,4)),(1,0,-1,0)))

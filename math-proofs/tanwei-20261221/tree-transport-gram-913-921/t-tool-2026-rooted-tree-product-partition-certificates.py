"""A437: anchored tree-product partition tests and universal radial stresses.

Nonroot labels 0..n-1; in squared distance tables label n is the root.
A graph specifies allowed or communication pairs as documented. All public
computations in this file use exact fractions, Python standard library only.
"""
from fractions import Fraction as F
from itertools import combinations
from collections import deque


def _pair(n,i,j):
    if not all(type(a) is int and 0<=a<n for a in (i,j)) or i==j:
        raise ValueError("bad unordered distinct pair")
    return min(i,j),max(i,j)


def _edges(n,J):
    return {_pair(n,*e) for e in J}


def _weights(n,w):
    R={}
    for (i,j),value in w.items():
        p=_pair(n,i,j)
        if p in R:
            raise ValueError("repeated unordered pair")
        R[p]=F(value)
    return {k:v for k,v in R.items() if v}


def partitions(n, forbidden=()):
    """Enumerate clique partitions (all partitions if no forbidden pairs)."""
    if type(n) is not int or n<1:
        raise ValueError("positive number of labels required")
    E=_edges(n,forbidden)
    def rec(i,P):
        if i==n:
            yield P
            return
        for k,B in enumerate(P):
            if all((j,i) not in E for j in B):
                yield from rec(i+1,P[:k]+(B+(i,),)+P[k+1:])
        yield from rec(i+1,P+((i,),))
    return rec(0,())


def _inside(P):
    return tuple(e for B in P for e in combinations(B,2))


def max_score(n,w,forbidden=()):
    W=_weights(n,w)
    best=None; count=0
    for P in partitions(n,forbidden):
        value=sum((W.get(e,F(0)) for e in _inside(P)),F(0))
        count+=1
        if best is None or value>best[0]:
            best=(value,P)
    return {"bound":best[0],"partition":best[1],"partitions":count}


def lift_partition_inequality(n,w,forbidden):
    """Validate max score on restricted partitions, lift with a uniform penalty.

    The returned coefficients give the same sharp score bound over ALL partitions.
    """
    E=_edges(n,forbidden); W=_weights(n,w)
    opt=max_score(n,W,E); B=opt["bound"]
    lam=F(0)
    for P in partitions(n):
        I=_inside(P); k=sum(e in E for e in I)
        if k:
            val=sum((W.get(e,F(0)) for e in I),F(0))
            lam=max(lam,(val-B)/k)
    for e in E:
        W[e]=W.get(e,F(0))-lam
    return {"bound":B,"penalty":lam,"weights":{k:v for k,v in W.items() if v}}


def _paths(n,communication,reference):
    if not 0<=reference<n:
        raise ValueError("invalid reference label")
    E=_edges(n,communication)
    J=[[] for i in range(n)]
    for a,b in sorted(E):
        J[a].append(b); J[b].append(a)
    Q=deque([reference]); P={reference:()}
    while Q:
        a=Q.popleft()
        for b in J[a]:
            if b in P: continue
            P[b]=P[a]+((min(a,b),max(a,b)),);Q.append(b)
    return P


def binary_axis_class(n,allowed):
    """Exact only for the binary 2/4 squared table with unit-distance root,
    connected complement, and triangle-free allowed graph.
    """
    E=_edges(n,allowed); C=set(combinations(range(n),2))-E
    if n<1: raise ValueError("positive number of labels required")
    if len(_paths(n,C,0))<n:
        return {"status":"unknown","reason":"saturation graph disconnected"}
    G=[set() for i in range(n)]
    for a,b in E: G[a].add(b);G[b].add(a)
    if any(G[a]&G[b] for a,b in E):
        return {"status":"unknown","reason":"allowed graph has a triangle"}
    a=next((i for i in range(n) if len(G[i])>2),None)
    if a is not None:
        return {"status":"no","degree_witness":a}
    # Component-wise two-colour incident edges; contradiction is an odd cycle.
    Q=[{},{}]
    unseen=set(E)
    while unseen:
        a,b=min(unseen)
        work=[((a,b),0)]
        colour={}
        for e,c in work:
            if e in colour:
                if colour[e]!=c: return {"status":"no","odd_cycle_component":tuple(sorted(colour))}
                continue
            colour[e]=c
            for x in e:
                for y in G[x]:
                    v=(min(x,y),max(x,y))
                    if v!=e: work.append((v,1-c))
        for e,c in colour.items():
            Q[c][e]=True
        unseen.difference_update(colour)
    return {"status":"yes","matchings":tuple(tuple(sorted(M)) for M in Q)}


def mixture_table(n, mixture, forbidden=()):
    """Exact squared table from (weight, partition) list, unit radius root n."""
    E=_edges(n,forbidden)
    S={ij:F(0) for ij in combinations(range(n),2)}
    total=F(0)
    for w,P in mixture:
        P=tuple(tuple(sorted(B)) for B in P)
        if any(not B for B in P) or sorted(i for B in P for i in B)!=list(range(n)):
            raise ValueError("invalid partition")
        I=_inside(P);z=F(w)
        if z<0 or any(ij in E for ij in I):
            raise ValueError("negative weight or forbidden within-block pair")
        total+=z
        for ij in I: S[ij]+=z
    if total!=1:
        raise ValueError("weights must sum to 1")
    D=[[F(0)]*(n+1) for _ in range(n+1)]
    for i in range(n):D[i][n]=D[n][i]=F(1)
    for (i,j),s in S.items():D[i][j]=D[j][i]=4*(1-s)
    return tuple(tuple(row) for row in D)


def rooted_stress(n,w,communication,reference,mu=F(1,100)):
    """Lift full-partition score inequality to a universal squared tree-product cut.

    Returns sparse coefficients for >=0. Communication edges do not need to
    be saturated for validity; their actual triangle gaps are charged.
    """
    W=_weights(n,w);mu=F(mu)
    if mu<=0:raise ValueError("mu must be positive")
    P=_paths(n,communication,reference)
    if len(P)!=n:raise ValueError("a connected communication graph is required")
    B=max_score(n,W)["bound"]
    L=sum(map(abs,W.values()))
    C=[F(0)]*n
    S={(reference,n):B+mu*L}
    def add(ij,z):S[ij]=S.get(ij,F(0))+z
    def add_K(i,j,z):
        add((i,n),z/2);add((j,n),z/2);add((i,j),-z/4)
    for (i,j),v in W.items():
        add_K(i,j,-v)
        C[i]+=abs(v);C[j]+=abs(v)
    for i in range(n):
        q=(2+1/(2*mu))*4*len(P[i])*C[i]
        for a,b in P[i]:add_K(a,b,q)
    return {"stress":{k:v for k,v in S.items() if v},"bound":B,"paths":P}


def evaluate(stress,D):
    return sum((c*F(D[i][j]) for (i,j),c in stress.items()),F(0))

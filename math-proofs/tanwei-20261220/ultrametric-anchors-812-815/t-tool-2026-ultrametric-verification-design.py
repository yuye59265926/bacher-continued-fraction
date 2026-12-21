"""A337: optimal ultrametric verification panels at the equal tolerance.
Requires sibling A335. Integer query slots; repetitions allowed for the
closed-form optimum. No general robust weighted network optimizer claimed.
"""
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import combinations,product
from pathlib import Path
from runpy import run_path

M=run_path(str(Path(__file__).with_name("t-tool-2026-ultrametric-violation-cuts.py")))
Verifier,cut,Q,key=(M[k] for k in ("Verifier","mincut","Q","key"))


@dataclass(frozen=True)
class Rule:
    members:tuple
    height:F
    children:tuple
    bins:tuple
    mode:str


def parts(u,C,t):
    """Equivalence classes of strict u<t on off diagonal; singleton at t<=0."""
    todo=set(C)
    out=[]
    while todo:
        a=min(todo)
        P=tuple(sorted({a}|{b for b in todo if u[a][b]<t}))
        out.append(P)
        todo.difference_update(P)
    return tuple(out)


def rules(u,tau):
    v=Verifier(u,tau,{})
    u,tau=v.u,v.tau
    out=[]
    todo=[tuple(range(v.n))]
    while todo:
        C=todo.pop()
        if len(C)<2:
            continue
        h=max(u[a][b] for a,b in combinations(C,2))
        children=parts(u,C,h)
        todo.extend(reversed(children))
        if h<=tau:
            out.append(Rule(C,h,children,(),"contracted"))
        else:
            tight=[parts(u,c,h-2*tau) for c in children]
            bins=tuple((A,B) for v,w in combinations(tight,2) for A,B in product(v,w))
            out.append(Rule(C,h,children,bins,"tight-bins"))
    return tuple(out)


def _strength(m,E):
    arcs={}
    for (a,b),c in E.items():
        arcs[a,b]=arcs[b,a]=F(c)
    return min((cut(m,arcs,0,b) for b in range(1,m)),key=lambda q:q.value)


def audit(u,tau,R,panel):
    """Return (rule, internal witness data) failures; empty means valid."""
    if type(R) is not int or R<1:
        raise ValueError("R must be a positive integer")
    n=len(u)
    if any(not 0<=a<b<n or type(c) is not int or c<0 for (a,b),c in panel.items()):
        raise ValueError("panel maps a<b to nonnegative integer slot counts")
    bad=[]
    for r in rules(u,tau):
        if r.mode=="tight-bins":
            for A,B in r.bins:
                c=sum(panel.get(key(a,b),0) for a,b in product(A,B))
                if c<R:
                    bad.append((r,(A,B,c)))
        else:
            loc={a:i for i,C in enumerate(r.children) for a in C}
            E=Counter()
            for (a,b),c in panel.items():
                if a in loc and b in loc and loc[a]!=loc[b] and c:
                    E[key(loc[a],loc[b])]+=c
            k=_strength(len(r.children),E)
            if k.value<R:
                bad.append((r,k))
    return tuple(bad)


def connected_multigraph(m,R):
    """Fewest edges with R-edge-connectivity on m>=2, repeated edges allowed."""
    if type(m) is not int or type(R) is not int or m<2 or R<1:
        raise ValueError("invalid size/connectivity")
    if m==2:
        return {(0,1):R}
    if R==1:
        return {(0,j):1 for j in range(1,m)}
    C=Counter()
    for i in range(m):
        C[key(i,(i+1)%m)]+=R//2
    if R%2:
        d=m//2
        for j in range((m+1)//2):
            C[key(j,j+d)]+=1
    return dict(C)


def minimum_unweighted(u,tau,R):
    """Exact cheapest count with unit costs, all pairs available, repetitions."""
    if type(R) is not int or R<1:
        raise ValueError("R must be a positive integer")
    P=Counter()
    for r in rules(u,tau):
        if r.mode=="tight-bins":
            for A,B in r.bins:
                P[key(A[0],B[0])]+=R
        else:
            for (a,b),c in connected_multigraph(len(r.children),R).items():
                P[key(r.children[a][0],r.children[b][0])]+=c
    return dict(P),sum(P.values())


def cheapest_no_faults(u,tau,prices):
    """Exact R=1 weighted optimum. Missing pairs in prices are unavailable.
    Higher R needs a survivable-network subsolver at contracted low nodes.
    """
    n=len(u)
    if any(not 0<=a<b<n or Q(c)<0 for (a,b),c in prices.items()):
        raise ValueError("invalid prices")
    C={e:Q(v) for e,v in prices.items()}
    chosen=[]
    for r in rules(u,tau):
        def cheapest(A,B):
            return min(((C[e],e) for a,b in product(A,B) if (e:=key(a,b)) in C),
                       default=None)
        if r.mode=="tight-bins":
            for A,B in r.bins:
                v=cheapest(A,B)
                if v is None:
                    raise ValueError("required tight bin has no available pair")
                chosen.append(v[1])
        else:
            m=len(r.children)
            E=[]
            for i,j in combinations(range(m),2):
                v=cheapest(r.children[i],r.children[j])
                if v is not None:
                    E.append((v,i,j))
            root=list(range(m))
            def find(x):
                while root[x]!=x:
                    root[x]=root[root[x]];x=root[x]
                return x
            c=0
            for v,i,j in sorted(E):
                a,b=find(i),find(j)
                if a!=b:
                    root[a]=b
                    chosen.append(v[1]);c+=1
            if c!=m-1:
                raise ValueError("available graph disconnected at a contracted low node")
    return {e:1 for e in chosen},sum((C[e] for e in chosen),F(0))


if __name__=="__main__":
    u=((0,2,3,3),(2,0,3,3),(3,3,0,2),(3,3,2,0))
    for R in (1,3):
        print("R",R,"counts",[(t,minimum_unweighted(u,t,R)[1]) for t in (0,F(1,2),3)])

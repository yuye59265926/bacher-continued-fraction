"""A336: exact 3-terminal cut encoding for two simultaneous low ultrametric pins.
Includes bidirectional witness converters and the disjoint-host tractable case.
Requires sibling t-tool-2026-ultrametric-violation-cuts.py (A335). Stdlib only.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

M=run_path(str(Path(__file__).with_name("t-tool-2026-ultrametric-violation-cuts.py")))
Verifier,closure,key,Q=(M[k] for k in ("Verifier","closure","key","Q"))


def components(n,edges):
    p=list(range(n))
    def root(x):
        while x!=p[x]:
            p[x]=p[p[x]];x=p[x]
        return x
    for a,b in edges:
        p[root(a)]=root(b)
    return tuple(root(x) for x in range(n))


def pinned_witness(ver,demands,erase=()):
    """Common precise test for any fixed erased list and positive hard caps.
    None means no feasible ultrametric for this erased set, not overall.
    """
    demands=tuple((a,b,Q(t)) for a,b,t in demands)
    n=ver.n
    if any(a==b or min(a,b)<0 or max(a,b)>=n for a,b,t in demands):
        raise ValueError("pins must have distinct valid endpoints")
    if any(t<=0 for a,b,t in demands):
        return None
    erase=set(erase)
    keep=set(ver.w)-erase
    lim=max([max(map(max,ver.u))+ver.tau]+[t for a,b,t in demands])+1
    U=[[lim]*n for _ in range(n)]
    for i in range(n):
        U[i][i]=F(0)
    for a,b in keep:
        U[a][b]=U[b][a]=ver.u[a][b]+ver.tau
    for a,b,t in demands:
        U[a][b]=U[b][a]=min(U[a][b],t)
    v=closure(U)
    if any(v[a][b]<ver.u[a][b]-ver.tau for a,b in keep):
        return None
    return v


@dataclass(frozen=True)
class Encoding:
    n:int
    graph:dict
    terminals:tuple
    reps:tuple
    blocks:tuple
    clones:tuple
    heavy:tuple
    U:tuple
    tests:dict
    pins:tuple
    tau:F=F(1,4)


def encode(n,edges,terminals,unit=True):
    """edges is mapping of i<j to positive rational graph-edge weight.
    unit=True requires unit input and creates simple unit-weight observations.
    unit=False uses exactly two new points and three large-weight tests.
    """
    G={e:Q(w) for e,w in edges.items()}
    if n<3 or len(terminals)!=3 or len(set(terminals))!=3 or not all(0<=t<n for t in terminals):
        raise ValueError("require three distinct original terminals")
    if any(not 0<=a<b<n or w<=0 for (a,b),w in G.items()):
        raise ValueError("invalid graph edge or weight")
    t1,t2,t3=terminals
    a,b=n,n+1
    protect=((a,b),(a,t3),(b,t3))
    block=[0]*n+[1,2]
    test=dict(G)
    clones=[]
    heavy=()
    if unit:
        if any(w!=1 for w in G.values()):
            raise ValueError("unweighted mode requires unit edges")
        for x,y in protect:
            for _ in range(len(G)+1):
                z=len(block)
                block.append(block[x])
                test[key(x,z)]=F(1);test[key(z,y)]=F(1)
                clones.append((x,y,z))
    else:
        C=1+sum(G.values())
        heavy=tuple(key(x,y) for x,y in protect)
        for e in heavy:
            test[e]=C
    U=tuple(tuple(0 if i==j else 1 if x==y else 3
                  for j,y in enumerate(block)) for i,x in enumerate(block))
    return Encoding(n,G,tuple(terminals),(a,b),tuple(block),tuple(clones),heavy,U,test,
                    ((t1,a,F(1,2)),(t2,b,F(1,2))))


def cost(enc,v):
    return sum((w for (a,b),w in enc.tests.items() if abs(v[a][b]-enc.U[a][b])>enc.tau),F(0))


def lift(enc,edge_cut):
    """Build a pinned ultrametric with cost no larger than given multiway cut."""
    edge_cut=set(edge_cut)
    if not edge_cut<=enc.graph.keys():
        raise ValueError("edge cut contains nonedges")
    C=components(enc.n,set(enc.graph)-edge_cut)
    if len({C[t] for t in enc.terminals})!=3:
        raise ValueError("not a feasible three-terminal cut")
    comp=list(C)+[C[enc.terminals[0]],C[enc.terminals[1]]]
    for x,y,z in enc.clones:
        if z!=len(comp):
            raise AssertionError("clone ordering broken")
        comp.append(comp[x])
    pin={key(a,b):t for a,b,t in enc.pins}
    return tuple(tuple(F(0) if a==b else pin.get(key(a,b),F(1) if ca==cb else F(3))
                       for b,cb in enumerate(comp)) for a,ca in enumerate(comp))


def decode(enc,v):
    """Any pinned ultrametric at cost <= total graph-edge weight yields a
    multiway cut of cost <= violation cost. Validation is exact.
    """
    if len(v)!=len(enc.U):
        raise ValueError("wrong number of points")
    J=Verifier(v,F(0),{})
    v=J.u
    if any(v[a][b]>t for a,b,t in enc.pins):
        raise ValueError("hard low pin violated")
    q=cost(enc,v)
    if q>sum(enc.graph.values()):
        raise ValueError("cost above protected decoding budget")
    cut=tuple(e for e in sorted(enc.graph) if abs(v[e[0]][e[1]]-1)>enc.tau)
    C=components(enc.n,set(enc.graph)-set(cut))
    if len({C[t] for t in enc.terminals})!=3:
        raise AssertionError("protected terminal separation broken")
    return cut


def disjoint_host_solution(ver,demands):
    """Exact additive optimizer when the center clusters hosting the
    outside-window low pins are pairwise disjoint. Raises on overlapping hosts.
    """
    used=set()
    out=[list(r) for r in ver.u]
    value=F(0)
    cert=[]
    for a,b,t in demands:
        t=Q(t)
        c=ver.down_cut(a,b)
        if c is None or not 0<t<c.threshold:
            raise ValueError("require positive, outside-window low pins")
        h=ver.u[a][b]
        C={v for v in range(ver.n) if ver.u[a][v]<=h}
        if C&used:
            raise ValueError("center host clusters are not pairwise disjoint")
        used.update(C)
        m=ver.witness(c,t)
        for x in C:
            for y in C:
                out[x][y]=min(m[x][y],h)
        value+=c.cost
        cert.append((tuple(sorted(C)),c))
    out=tuple(map(tuple,out))
    assert ver.violation_cost(out)==value
    return value,out,tuple(cert)

def constant_center_solution(ver,demands):
    """Exact optimizer for any number of positive caps on a one-level center."""
    demands=tuple((a,b,Q(t)) for a,b,t in demands)
    h=ver.u[0][1]
    n=ver.n
    if any(ver.u[a][b]!=h for a in range(n) for b in range(a+1,n)):
        raise ValueError("center is not one-level")
    if any(not 0<=a<n or not 0<=b<n or a==b or t<=0 for a,b,t in demands):
        raise ValueError("invalid positive hard cap")
    low=[(a,b) for a,b,t in demands if t<h-ver.tau]
    comp=components(n,low)
    r=min([h]+[t for a,b,t in demands])/2
    outer=h-ver.tau if h>ver.tau else r
    small=min(r,outer)
    out=tuple(tuple(F(0) if a==b else small if comp[a]==comp[b] else outer
                    for b in range(n)) for a in range(n))
    val=sum((w for (a,b),w in ver.w.items() if comp[a]==comp[b]),F(0))
    assert ver.violation_cost(out)==val
    assert all(out[a][b]<=t for a,b,t in demands)
    return val,out,comp


if __name__=="__main__":
    E={(0,1):1,(0,2):1,(1,2):1}
    K=encode(3,E,(0,1,2))
    x=lift(K,E)
    print("test count",len(K.tests),"cost",cost(K,x),"decoded",decode(K,x))

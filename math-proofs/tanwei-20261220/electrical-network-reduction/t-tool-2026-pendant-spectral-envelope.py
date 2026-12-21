"""A270: exact exterior spectral envelope via one port per leaking vertex.

Depends on original A269 (t-tool-2026-short-spectral-certificate.py).
Finite undirected positive networks, rational input. Outputs the grounded
current pencil of the sharp pendant exterior (including multiple clusters).
"""
from dataclasses import dataclass
from fractions import Fraction as F
from pathlib import Path
import importlib.util
import sys

NAME="short_spectral_certificate"
if NAME not in sys.modules:
    spec=importlib.util.spec_from_file_location(
        NAME, Path(__file__).with_name("t-tool-2026-short-spectral-certificate.py"))
    mod=importlib.util.module_from_spec(spec)
    sys.modules[NAME]=mod
    spec.loader.exec_module(mod)
from short_spectral_certificate import inertia, _edges, _lap, _solve


@dataclass(frozen=True)
class Pencil:
    port_vertices: tuple
    basis_pairs: tuple  # one unit at v, sink at anchor
    original_current: tuple
    shorted_current: tuple
    safe_top: F

    @property
    def dimension(self):
        return len(self.basis_pairs)

    def count_above(self,factor):
        a=F(factor)
        return inertia(tuple(tuple(a*y-x for x,y in zip(r,s))
            for r,s in zip(self.original_current,self.shorted_current)))[2]

    def bracket(self,index=1,rounds=35):
        if (not isinstance(index,int) or not 1<=index<=self.dimension or
                not isinstance(rounds,int) or rounds<0):
            raise ValueError("invalid requested eigenvalue index or round count")
        lo,hi=F(1),self.safe_top
        for _ in range(rounds):
            v=(lo+hi)/2
            if self.count_above(v)>=index:
                lo=v
            else:
                hi=v
        return lo,hi


def _validate(n,arcs,leak,groups):
    if not isinstance(n,int) or n<1:
        raise ValueError("positive vertex count required")
    E=tuple(_edges(n,arcs))
    leak=tuple(map(F,leak))
    if len(leak)!=n or any(x<0 for x in leak):
        raise ValueError("invalid port conducts")
    V=set(range(n))
    adj={v:set() for v in V}
    for u,v,w in E:
        adj[u].add(v)
        adj[v].add(u)
    C=tuple(tuple(sorted(g)) for g in groups)
    seen=set()
    root=list(range(n))
    for g in C:
        if not g or len(set(g))!=len(g) or not set(g)<=V or seen.intersection(g):
            raise ValueError("invalid disjoint interior groups")
        todo=[g[0]]
        visited={g[0]}
        while todo:
            for v in adj[todo.pop()].intersection(g)-visited:
                visited.add(v)
                todo.append(v)
        if visited!=set(g):
            raise ValueError("each group must be connected in the region")
        seen.update(g)
        for v in g:
            root[v]=g[0]
    visited=set()
    comps=[]
    for u in sorted(V):
        if u in visited:
            continue
        this={u}
        visited.add(u)
        todo=[u]
        while todo:
            for v in adj[todo.pop()]-visited:
                visited.add(v)
                this.add(v)
                todo.append(v)
        ports=tuple(v for v in sorted(this) if leak[v])
        if not ports:
            raise ValueError("each known component must have a positive port")
        comps.append(ports)
    return E,leak,C,root,tuple(comps)


def _current_energy(n,E,anchors,basis):
    A=_lap(n,E)
    V=[v for v in range(n) if v not in set(anchors)]
    pos={u:i for i,u in enumerate(V)}
    G=_solve([[A[i][j] for j in V] for i in V],
             [[F(i==v)-F(i==a) for v,a in basis] for i in V])
    def get(v,j):
        return G[pos[v]][j] if v in pos else F(0)
    return [[get(v,j)-get(a,j) for j in range(len(basis))] for v,a in basis]


def port_pencils(n,internal,leak,groups):
    """Sharp universal spectrum when known H and aggregate port conductances fixed."""
    E,h,C,root,comps=_validate(n,internal,leak,groups)
    ports=tuple(sorted(v for p in comps for v in p))
    anchors=tuple(p[0] for p in comps)
    basis=tuple((v,p[0]) for p in comps for v in p[1:])
    m=len(basis)
    if not m:
        return Pencil(ports,basis,(),(),F(1))
    orig=_current_energy(n,E,anchors,basis)
    ids={v:i for i,v in enumerate(sorted(set(root)))}
    def group(v):
        return ids[root[v]]
    E2=[(group(u),group(v),w) for u,v,w in E if root[u]!=root[v]]
    short=_current_energy(len(ids),E2,tuple(group(v) for v in anchors),
        tuple((group(v),group(a)) for v,a in basis))
    for i,(v,a) in enumerate(basis):
        for j,(w,b) in enumerate(basis):
            p=(1/h[v] if v==w else F(0))+(1/h[a] if a==b else F(0))
            orig[i][j]+=p
            short[i][j]+=p
    M=max(sum(abs(x) for x in r) for r in orig)
    upper=max(F(1),M*max(h[v] for v,a in basis))
    return Pencil(ports,basis,tuple(map(tuple,orig)),tuple(map(tuple,short)),upper)


def pendant_network(n,internal,leak,groups):
    """Explicit sharp exterior, serving as a direct spectral witness."""
    E,h,C,root,comps=_validate(n,internal,leak,groups)
    outside=[]
    rows=list(E)
    for v,w in enumerate(h):
        if w>0:
            b=n+len(outside)
            outside.append(b)
            rows.append((v,b,w))
    return n+len(outside),tuple(rows),tuple(outside),C


def from_network(n,edges,boundary,region,groups):
    """Extract (H, aggregate exit strengths) from a more detailed finite network."""
    B=set(boundary)
    region=tuple(sorted(set(region)))
    if (not B or not B<=set(range(n)) or not region
            or not set(region)<=set(range(n))-B):
        raise ValueError("nonempty interior region required")
    ids={v:i for i,v in enumerate(region)}
    h=[F(0)]*len(ids)
    internal=[]
    for u,v,w in _edges(n,edges):
        if u in ids and v in ids:
            internal.append((ids[u],ids[v],w))
        elif u in ids:
            h[ids[u]]+=w
        elif v in ids:
            h[ids[v]]+=w
    groups=tuple(tuple(g) for g in groups)
    if any(v not in ids for g in groups for v in g):
        raise ValueError("the contraction groups must lie in the selected region")
    return port_pencils(len(ids),internal,h,tuple(tuple(ids[v] for v in g) for g in groups))

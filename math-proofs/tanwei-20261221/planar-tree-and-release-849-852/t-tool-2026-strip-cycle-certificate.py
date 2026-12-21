"""A375: exact weighted strip automata for optional pinned teeth.

A normalized state z means actual position i*v+z at phase i % period.
All distances are squared using the rational diagonal metric supplied.
Exact for given states, not automatically exact for a continuum of positions.
"""
from fractions import Fraction as F
from itertools import product
from math import isqrt


def grid(box, denominator, dimension):
    """Full rational grid in [-box,box]^dimension; box is a positive integer."""
    if min(box, denominator, dimension) < 1:
        raise ValueError("positive grid dimensions required")
    a = [F(i, denominator) for i in range(-box * denominator, box * denominator + 1)]
    return tuple(product(a, repeat=dimension))


def radius_error(weights, denominator):
    """Two independently rounded endpoints move by <= this rational amount."""
    w=tuple(map(F,weights))
    if not w or min(w)<=0 or denominator<1:
        raise ValueError("positive metric weights and denominator required")
    s=sum(w); k=isqrt(s.numerator//s.denominator)
    return F(k+(k*k<s),denominator)


def compile_strip(v, weights, leaves, states, radius2):
    """leaves[phase] lists optional tooth ends in coordinates relative to i*v.

    Return a dictionary with exact unlifted neighbors, lifted adjacency, and
    the charge for each phase and grid state. Edges carry destination charge.
    """
    r2 = F(radius2)
    v, weights = tuple(map(F, v)), tuple(map(F, weights))
    z = tuple(dict.fromkeys(tuple(map(F, a)) for a in states))
    goals = tuple(tuple(tuple(map(F, x)) for x in row) for row in leaves)
    dim, s, p = len(v), len(z), len(goals)
    if (not dim or not s or not p or len(weights) != dim or min(weights) <= 0
            or r2 < 0 or any(len(x) != dim for x in z)
            or any(len(x) != dim for row in goals for x in row)):
        raise ValueError("invalid strip")
    def d2(a, b, drift):
        return sum(w * (y - x + u)**2 for w, x, y, u in zip(weights, a, b, drift))
    zero = (F(0),) * dim
    hop = tuple(tuple(j for j, b in enumerate(z) if d2(a, b, v) <= r2) for a in z)
    costs = tuple(tuple(sum(d2(x, a, zero) > r2 for x in row) for a in z)
                  for row in goals)
    edges = []
    for i in range(p):
        j = (i + 1) % p
        edges.extend(tuple((j*s + b, costs[j][b]) for b in row) for row in hop)
    return dict(z=z, v=v, w=weights, r2=r2, p=p, hop=hop, c=costs,
                edges=tuple(edges))


def anchored_grid(strip, steps, a0, aN):
    """Minimum release count and one path on given states; None if grid fails.

    Endpoints a0 and aN are relative to 0*v and steps*v; need not be on grid.
    Optional teeth are counted only at indices 1 through steps-1.
    """
    z, v, w, r2, p, hop, c = (strip[k] for k in ("z", "v", "w", "r2", "p", "hop", "c"))
    a0, aN = tuple(map(F, a0)), tuple(map(F, aN))
    if steps < 1 or len(a0) != len(v) or len(aN) != len(v):
        raise ValueError("bad endpoints")
    def edge(a,b):
        return sum(wj*(y-x+u)**2 for wj,x,y,u in zip(w,a,b,v)) <= r2
    if steps == 1:
        return (0, (a0,aN)) if edge(a0,aN) else None
    d = {j: c[1%p][j] for j,b in enumerate(z) if edge(a0,b)}
    parents = []
    for i in range(2, steps):
        back, dd = {}, {}
        for a,f in d.items():
            for b in hop[a]:
                val = f + c[i%p][b]
                if b not in dd or val < dd[b]:
                    dd[b], back[b] = val, a
        parents.append(back)
        d = dd
    wins = [(f,j) for j,f in d.items() if edge(z[j],aN)]
    if not wins:
        return None
    val,j = min(wins)
    seq=[j]
    for back in reversed(parents):
        j=back[j]; seq.append(j)
    return val, (a0,) + tuple(z[j] for j in reversed(seq)) + (aN,)


def _components(edges):
    n=len(edges); rev=[[] for _ in edges]; finish=[]; seen=set()
    for a, row in enumerate(edges):
        for b,_ in row:
            rev[b].append(a)
    for root in range(n):
        if root in seen:
            continue
        seen.add(root); stack=[(root,iter(edges[root]))]
        while stack:
            u,it=stack[-1]
            ent=next(it,None)
            if ent is None:
                finish.append(u); stack.pop()
            elif ent[0] not in seen:
                v=ent[0]; seen.add(v); stack.append((v,iter(edges[v])))
    seen.clear()
    for root in reversed(finish):
        if root in seen:
            continue
        seen.add(root); st=[root]; part=[]
        while st:
            u=st.pop(); part.append(u)
            for v in rev[u]:
                if v not in seen:
                    seen.add(v); st.append(v)
        yield part


def _karp(edges):
    if len(edges)==1 and not edges[0]:
        return None
    n=len(edges); init=[0]+[None]*(n-1)
    def update(d):
        out=[None]*n
        for j,x in enumerate(d):
            if x is not None:
                for i,c in edges[j]:
                    if out[i] is None or x+c<out[i]:
                        out[i]=x+c
        return out
    d=init
    for _ in edges:
        d=update(d)
    last=d; best=[None]*n; d=init
    for k in range(n):
        for i,x in enumerate(d):
            if x is not None and last[i] is not None:
                a=F(last[i]-x,n-k)
                if best[i] is None or a>best[i]:
                    best[i]=a
        d=update(d)
    return min(a for a in best if a is not None)


def verify_mean(edges, mean, potentials, cycle):
    """Cold linear-time certificate check (given graph). Cycle omits last repeat."""
    if len(potentials)!=len(edges) or not cycle or len(set(cycle))!=len(cycle):
        return False
    if any(not 0<=u<len(edges) for u in cycle):
        return False
    q,p=mean.denominator,mean.numerator
    for u,row in enumerate(edges):
        for v,c in row:
            if q*c-p+potentials[u]-potentials[v]<0:
                return False
    return all(any(x==v and q*c-p+potentials[u]-potentials[v]==0
                   for x,c in edges[u])
               for u,v in zip(cycle,cycle[1:]+cycle[:1]))


def min_mean(strip):
    """Exact minimum cycle release mean with potentials and a tight real cycle."""
    edges=strip["edges"]
    means=[]
    for group in _components(edges):
        index={u:j for j,u in enumerate(group)}
        sub=tuple(tuple((index[v],w) for v,w in edges[u] if v in index)
                  for u in group)
        m=_karp(sub)
        if m is not None:
            means.append(m)
    if not means:
        return None
    m=min(means); q,p=m.denominator,m.numerator
    pot=[0]*len(edges)
    for _ in edges:
        changed=False
        for u,row in enumerate(edges):
            for v,c in row:
                z=pot[u]+q*c-p
                if z<pot[v]:
                    pot[v]=z; changed=True
        if not changed:
            break
    else:
        raise ArithmeticError("negative cycle after Karp")
    tight=tuple(tuple((v,c) for v,c in row if pot[u]+q*c-p==pot[v])
                for u,row in enumerate(edges))
    for group in _components(tight):
        if len(group)==1 and all(v!=group[0] for v,_ in tight[group[0]]):
            continue
        pool=set(group); u=group[0]; first={}; path=[]
        while u not in first:
            first[u]=len(path); path.append(u)
            u=next(v for v,c in tight[u] if v in pool)
        cyc=tuple(path[first[u]:])
        assert verify_mean(edges,m,pot,cyc)
        return m,tuple(pot),cyc
    raise ArithmeticError("no tight cycle")

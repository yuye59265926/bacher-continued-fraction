"""A288: exact residue-forest factors and tail-length support circulation.

Standard library. Caller supplies exact signed residue matrices on forest
supports (or just positive-definite component memberships to support_fibre).
No fitting poles, numerical rank thresholds, or arbitrary response validation.
"""
from collections import deque
from dataclasses import dataclass
from fractions import Fraction as F


def _q(x):
    if isinstance(x, float):
        raise ValueError("supply an exact rational, not float")
    return F(x)


def _tree_parts(diag, signed_edges):
    r = {i: _q(x) for i, x in diag.items()}
    if any(x < 0 for x in r.values()):
        raise ValueError("negative residue diagonal")
    adj = {i: {} for i in r}
    edges = {}
    for (u, v), p in signed_edges.items():
        if u not in adj or v not in adj or u == v or v in adj[u]:
            raise ValueError("inconsistent vertices or repeated edge")
        if not p:
            raise ValueError("send only nonzero residue edges")
        p = abs(_q(p))
        adj[u][v] = adj[v][u] = p
        edges[u, v] = p
    done = set()
    for root in r:
        if root in done or (not r[root] and not adj[root]):
            continue
        parent = {root: None}
        order = [root]
        for u in order:
            for v in adj[u]:
                if v == parent[u]:
                    continue
                if v in parent:
                    raise ValueError("residue support must be a forest")
                parent[v] = u
                order.append(v)
        done.update(order)
        yield r, adj, edges, parent, order


def _eliminate(r, adj, parent, order, b):
    pivot = {u: r[u] for u in order}
    rhs = {u: b.get(u, F(0)) for u in order}
    for u in reversed(order[1:]):
        v = parent[u]
        p = adj[u][v]
        if pivot[u] <= 0:
            raise ValueError("non-PSD residue block (nonpositive proper pivot)")
        pivot[v] -= p * p / pivot[u]
        rhs[v] += p * rhs[u] / pivot[u]
    if pivot[order[0]] < 0:
        raise ValueError("non-PSD residue block (negative final pivot)")
    return pivot, rhs


def classify(diag, signed_edges):
    """Return ((vertices, 'PD' or 'singular'),...), omitting isolated zeros."""
    out = []
    for r, adj, _, parent, order in _tree_parts(diag, signed_edges):
        p, _ = _eliminate(r, adj, parent, order, {})
        out.append((tuple(order), "PD" if p[order[0]] else "singular"))
    return tuple(out)


def allocate(diag, signed_edges, b):
    """For each PD block choose b>=0 with nonempty support; singular requires b=0.

    Returns (edge endpoint ordered diagonals, vertex slacks). Each edge's
    off-diagonal is unchanged from signed_edges. Scaling b within one PD
    block does not change the allocation.
    """
    b = {u: _q(x) for u, x in b.items()}
    if any(u not in diag or x < 0 for u, x in b.items()):
        raise ValueError("invalid b")
    h, t = {}, {u: F(0) for u in diag}
    for r, adj, edges, parent, order in _tree_parts(diag, signed_edges):
        root = order[0]
        pivot, rhs = _eliminate(r, adj, parent, order, b)
        if pivot[root]:
            if rhs[root] <= 0:
                raise ValueError("PD block requires positive b somewhere")
            h[root] = rhs[root] / pivot[root]
        else:
            if rhs[root]:
                raise ValueError("singular block forbids positive b")
            h[root] = F(1)
        for u in order[1:]:
            v = parent[u]
            h[u] = (rhs[u] + adj[u][v] * h[v]) / pivot[u]
        for u in order:
            t[u] = b.get(u, F(0)) / h[u]
    if any(x and u not in h for u, x in b.items()):
        raise ValueError("zero isolated block forbids positive b")
    ends = {}
    for (u, v), p in signed_edges.items():
        p = abs(_q(p))
        ends[u, v] = (p*h[v]/h[u], p*h[u]/h[v])
    return ends, t


@dataclass(frozen=True)
class SupportFibre:
    support: tuple     # one set of tail vertices per PD component
    dimension: int
    alternative: tuple | None
    unique: bool


def _circulation(groups, quotas, omit):
    """groups and interval quotas are indexed by nonnegative integers."""
    s, t = 0, 1
    vg = len(groups) + 2
    ss = vg + len(quotas)
    tt = ss + 1
    g = [[] for _ in range(tt + 1)]
    bal = [0] * ss
    witness = []

    def arc(u, v, cap):
        item = [v, cap, len(g[v])]
        g[v].append([u, 0, len(g[u])])
        g[u].append(item)
        return item

    def bound(u, v, low, high):
        bal[u] -= low
        bal[v] += low
        return arc(u, v, high-low)

    for j, row in enumerate(groups):
        vs = [i for i in row if (j, i) != omit]
        if not vs:
            return None
        bound(s, j+2, 1, len(vs))
        for i in vs:
            witness.append((j, i, bound(j+2, vg+i, 0, 1)))
    for i, (low, high) in enumerate(quotas):
        bound(vg+i, t, low, high)
    bound(t, s, 0, sum(high for _, high in quotas))
    goal = 0
    for u, h in enumerate(bal):
        if h > 0:
            arc(ss, u, h)
            goal += h
        elif h < 0:
            arc(u, tt, -h)

    while goal:
        ptr = {ss: None}
        todo = deque([ss])
        while todo and tt not in ptr:
            u = todo.popleft()
            for e in g[u]:
                v, cap, j = e
                if cap and v not in ptr:
                    ptr[v] = (u, e)
                    todo.append(v)
        if tt not in ptr:
            return None
        v, delta = tt, goal
        while v != ss:
            u, e = ptr[v]
            delta = min(delta, e[1])
            v = u
        v = tt
        while v != ss:
            u, e = ptr[v]
            e[1] -= delta
            g[v][e[2]][1] += delta
            v = u
        goal -= delta

    out = [set() for _ in groups]
    for j, i, item in witness:
        if item[1] == 0:
            out[j].add(i)
    return tuple(frozenset(row) for row in out)


def _support(pd_components, quota_by_vertex):
    vs = tuple(quota_by_vertex)
    bounds = tuple(quota_by_vertex[v] for v in vs)
    o = {v: i for i, v in enumerate(vs)}
    rows = tuple(tuple(sorted({o[v] for v in comp if v in o and bounds[o[v]][1]}))
                 for comp in pd_components)
    one = _circulation(rows, bounds, None)
    if one is None:
        return None
    dim = sum(high for _, high in bounds) - len(rows)
    assert dim >= 0
    two = None
    if dim == 0:
        for j, row in enumerate(one):
            i, = row
            two = _circulation(rows, bounds, (j, i))
            if two is not None:
                break
    decode = lambda ans: tuple(frozenset(vs[i] for i in row) for row in ans)
    return SupportFibre(decode(one), dim, None if two is None else decode(two),
                        dim == 0 and two is None)


def support_fibre(pd_components, tail_lengths):
    """At most one tail at each vertex: fixed pole count. None = infeasible.

    Zero-dimensional alternative is searched in support assignments. With
    positive dimension, even the returned single pattern admits variation.
    """
    if any(type(n) is not int or n < 0 for n in tail_lengths.values()):
        raise ValueError("tail lengths must be nonnegative integers")
    return _support(pd_components, {u: (n, n) for u, n in tail_lengths.items()})


@dataclass(frozen=True)
class MultiTailFibre:
    modal_fibre: SupportFibre
    tail_rows: dict       # u -> per label, tuple of PD-component indices
    unique: bool          # includes ambiguities internal to a multi-tail attachment


def multi_tail_fibre(pd_components, tail_lengths):
    """Each value is the tuple of lengths of actual distinct labeled tails.

    At a given u, input component IDs must be from pairwise distinct poles;
    this is automatic for real residue components at u. The returned split
    is one valid choice; masses may still vary. Empty tuple means no tail.
    """
    ls = {u: tuple(ell) for u, ell in tail_lengths.items()}
    if any(type(n) is not int or n <= 0 for ell in ls.values() for n in ell):
        raise ValueError("each listed tail is an actual positive-length path")
    ans = _support(pd_components, {u:(max(ell, default=0), sum(ell)) for u, ell in ls.items()})
    if ans is None:
        return None
    out = {}
    for u, ell in ls.items():
        ids = [j for j, row in enumerate(ans.support) if u in row]
        offset = 0
        per_label = []
        for n in ell:
            per_label.append(tuple(ids[(offset+k) % len(ids)] for k in range(n)))
            offset += n
        out[u] = tuple(per_label)
    return MultiTailFibre(ans, out, ans.unique and all(len(ell) <= 1 for ell in ls.values()))

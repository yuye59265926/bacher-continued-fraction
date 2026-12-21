"""A338: minimum-cost verification panels for a two-level ultrametric.

Leaves 0..n-1 have mutual distance a; n..n+k-1 are singleton
outer leaves. All other distances are h. Missing menu pairs are unavailable.
One measurement per pair, closed error tau and strictly larger escape delta,
one violation suffices. Weights nonnegative and rational. Standard library only.

design(...) returns (cost, sorted_pairs) or None, exact.
In the interacting window auto uses a unit-cost fast path, a polynomial
two-matroid algorithm for k<=2, or a 3**n-style partition DP otherwise.
solver='partition' is useful as a small independent optimizer in that window.
"""
from fractions import Fraction
from functools import lru_cache
from itertools import combinations


def rational(x):
    if not isinstance(x, (int, str, Fraction)):
        raise TypeError("use int, Fraction, or an exact rational string")
    return Fraction(x)


def pair(x, y):
    return min(x, y), max(x, y)


def menu(n, k, weights):
    if n < 2 or k < 1:
        raise ValueError("need n>=2 inner leaves and k>=1 singleton outer leaves")
    out = {}
    for (x, y), val in weights.items():
        e = pair(x, y)
        val = rational(val)
        if not 0 <= e[0] < e[1] < n+k or val < 0 or e in out:
            raise ValueError("invalid, negative cost, or duplicate unordered edge")
        out[e] = val
    return out


def window(a, h, tau, delta):
    a, h, tau, delta = map(rational, (a, h, tau, delta))
    if not (0 < a < h and 0 <= tau <= delta):
        raise ValueError("require 0<a<h and 0<=tau<=delta")
    return a, h, tau, delta


def components(vertices, edges):
    p = {x: x for x in vertices}

    def root(x):
        while p[x] != x:
            p[x] = p[p[x]]
            x = p[x]
        return x

    for x, y in edges:
        p[root(x)] = root(y)
    ans = {}
    for x in p:
        ans.setdefault(root(x), set()).add(x)
    return tuple(ans.values())


def mst(vertices, weights, forced=()):
    p = {x: x for x in vertices}
    chosen = set(forced)

    def root(x):
        while p[x] != x:
            p[x] = p[p[x]]
            x = p[x]
        return x

    for x, y in chosen:
        p[root(x)] = root(y)
    for e in sorted(weights, key=lambda e: (weights[e], e)):
        x, y = e
        if root(x) != root(y):
            p[root(x)] = root(y)
            chosen.add(e)
    if len({root(x) for x in p}) > 1:
        return None
    return chosen


def adequate(n, k, pairs, a, h, tau, delta):
    """Polynomial verifier for every supported window, returning bool."""
    a, h, tau, delta = window(a, h, tau, delta)
    if isinstance(pairs, dict):
        pairs = pairs.keys()
    E = set(menu(n, k, {tuple(e): 0 for e in pairs}))
    A, B = range(n), range(n, n+k)
    F = {e for e in E if e[1] < n}
    parts = components(A, F)
    if len(components(range(n+k), E)) != 1:
        return False
    if h+tau > a+delta and len(parts) != 1:
        return False
    if a > delta and len(F) != n*(n-1)//2:
        return False
    if h <= delta:
        return True
    if any(e not in E for e in combinations(B, 2)):
        return False
    if a >= h-2*tau:
        return all((x, y) in E for x in A for y in B)
    return all(any((x, y) in E for x in S) for S in parts for y in B)


def partition_opt(n, k, E):
    """Exact interactive core via subset partition. Excludes the anchor clique."""
    A = range(n)
    B = range(n, n+k)
    F = {e: w for e, w in E.items() if e[1] < n}
    block = {}
    for mask in range(1, 1 << n):
        S = {i for i in A if mask >> i & 1}
        T = mst(S, {e: w for e, w in F.items() if set(e) <= S})
        if T is None:
            continue
        for b in B:
            cand = [((x, b), E[x, b]) for x in S if (x, b) in E]
            if not cand:
                break
            T.add(min(cand, key=lambda ew: (ew[1], ew[0]))[0])
        else:
            block[mask] = (sum(E[e] for e in T), tuple(sorted(T)))

    @lru_cache(None)
    def dp(mask):
        if not mask:
            return 0, ()
        pivot = mask & -mask
        avail = mask ^ pivot
        sub = avail
        best = None
        while True:
            s = sub | pivot
            if s in block and (q := dp(mask ^ s)) is not None:
                c = block[s]
                v = c[0]+q[0], c[1]+q[1]
                if best is None or v < best:
                    best = v
            if not sub:
                return best
            sub = (sub-1) & avail

    ans = dp((1 << n)-1)
    return None if ans is None else set(ans[1])


def maximum_common_independent(weights, independent1, independent2):
    """Weighted matroid intersection; exact rational weights.

    Two independence oracles take frozensets of ground-set labels. Explore
    every possible cardinality, taking least cost then fewest arcs for each
    augmenting path. Correctness assumes the supplied oracles define matroids.
    """
    E = tuple(weights)
    w = tuple(rational(weights[x]) for x in E)
    m = len(E)
    I = frozenset()
    best, bestw = I, 0
    s, t = m, m+1

    def ind(f, J):
        return f(frozenset(E[i] for i in J))

    while True:
        arcs = []
        for x in range(m):
            if x in I:
                continue
            plus = I | {x}
            if ind(independent1, plus):
                arcs.append((s, x, -w[x]))
            if ind(independent2, plus):
                arcs.append((x, t, 0))
            for y in sorted(I):
                J = plus - {y}
                if ind(independent1, J):
                    arcs.append((y, x, -w[x]))
                if ind(independent2, J):
                    arcs.append((x, y, w[y]))
        dist = [None]*(m+2)
        pred = [None]*(m+2)
        dist[s] = (0, 0)
        for _ in range(m+1):
            changed = False
            for u, v, c in arcs:
                if dist[u] is None:
                    continue
                d = (dist[u][0]+c, dist[u][1]+1)
                if dist[v] is None or d < dist[v]:
                    dist[v], pred[v] = d, u
                    changed = True
            if not changed:
                break
        if dist[t] is None:
            return frozenset(E[i] for i in best)
        P = set()
        u = t
        while u != s:
            u = pred[u]
            if u != s:
                assert u is not None and u not in P
                P.add(u)
        J = I ^ P
        assert len(J) == len(I)+1 and ind(independent1, J) and ind(independent2, J)
        I = J
        sw = sum(w[i] for i in I)
        if sw > bestw:
            best, bestw = I, sw


def design(n, k, weights, a, h, tau, delta, *, solver="auto"):
    if solver not in ("auto", "partition", "intersection"):
        raise ValueError("unknown solver")
    E = menu(n, k, weights)
    a, h, tau, delta = window(a, h, tau, delta)
    A, B = range(n), range(n, n+k)
    F = {e: w for e, w in E.items() if e[1] < n}
    strict_inner = h+tau > a+delta

    def pack(edges):
        return None if edges is None else (sum((E[e] for e in edges), Fraction(0)),
                                            tuple(sorted(edges)))

    if h <= delta:
        T = mst(A, F) if strict_inner else set()
        return None if T is None else pack(mst(range(n+k), E, T))

    Q = set(combinations(B, 2))
    if not Q <= E.keys():
        return None
    if a > delta:
        AA = set(combinations(A, 2))
        if not AA <= E.keys():
            return None
        Q |= AA
    if a >= h-2*tau:
        AB = {(x,b) for x in A for b in B}
        if not AB <= E.keys():
            return None
        Q |= AB
        if strict_inner and a <= delta:
            T = mst(A, F)
            if T is None:
                return None
            Q |= T
        return pack(Q)

    def cover(S):
        ans = mst(S, {e:w for e,w in F.items() if e[0] in S and e[1] in S})
        if ans is None:
            return None
        for b in B:
            spokes = [(x,b) for x in S if (x,b) in E]
            if not spokes:
                return None
            ans.add(min(spokes, key=lambda e: (E[e], e)))
        return ans

    if a > delta or strict_inner:
        T = cover(set(A))
        return None if T is None else pack(Q | T)
    E1 = {e:w for e,w in E.items() if e not in Q}
    if solver == "auto" and len(set(E1.values())) <= 1:
        for S in components(A, F):
            T = cover(S)
            if T is None:
                return None
            Q |= T
        return pack(Q)
    if solver == "partition" or (k > 2 and solver == "auto"):
        T = partition_opt(n, k, E1)
        return None if T is None else pack(Q | T)
    if k > 2:
        raise ValueError("weighted two-matroid solver supports only k<=2")

    def oracle(b):
        Gb = tuple(e for e in E1 if e[1] < n or e[1] == b)
        V = (*A, b)
        return lambda D: len(components(V, (e for e in Gb if e not in D))) == 1

    M1, M2 = oracle(n), oracle(n+min(k-1, 1))
    if not M1(frozenset()) or not M2(frozenset()):
        return None
    omit = maximum_common_independent(E1, M1, M2)
    return pack(Q | (E1.keys() - omit))


def three_matching_gadget(q, triples):
    """Hardness map: q elements in each of 3 parts (0-based).
    Returns n, k, menu, colors, budget for window (1,3,1/4,5/2).
    Colors are one per inner point; menu has weights 1 and 4 only.
    """
    triples = sorted(set(map(tuple, triples)))
    if q < 1 or any(len(t) != 3 or any(not 0 <= x < q for x in t) for t in triples):
        raise ValueError("invalid 3DM instance")
    n = 6*q + 3*len(triples)
    W = {}
    c = []
    for j in range(3):
        for i in range(q):
            u = 2*(j*q+i)
            W[u, u+1] = 4
            c += [(j+1) % 3, (j+2) % 3]
    for i, t in enumerate(triples):
        z = 6*q+3*i
        c += [0, 1, 2]
        W[z,z+1] = W[z+1,z+2] = 4
        for j in range(3):
            W[2*(j*q+t[j]),z+j] = 4
    W.update({(x,n+c[x]):1 for x in range(n)})
    W.update({e:1 for e in combinations(range(n,n+3),2)})
    return n, 3, W, tuple(c), 4*n-n//3+3

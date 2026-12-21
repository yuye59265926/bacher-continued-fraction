"""Exact interval feasibility of rooted tree distances with affine depths.
Input leaves 0..n-1; distinguished root ID n. Standard library, rational data.
feasible_intervals(heights, bounds, (a,b)): closed parameter intervals.
tree_at(heights, bounds, t): positive completion (root ID, weighted edges)
or a local/path obstruction; zero-length edges encode coincident labels.
heights[i]=(intercept,slope), bounds[(i,j)]=(lower,upper_or_None), i<j.
"""
from fractions import Fraction as F


class DSU:
    def __init__(self, n):
        self.p = list(range(n))
        self.sz = [1] * n
        self.log = []

    def find(self, a):
        while a != self.p[a]:
            a = self.p[a]
        return a

    def union(self, a, b):
        a, b = self.find(a), self.find(b)
        if a == b:
            return False
        if self.sz[a] < self.sz[b]:
            a, b = b, a
        self.p[b] = a
        self.sz[a] += self.sz[b]
        self.log.append((a, b))
        return True

    def restore(self, k):
        while len(self.log) > k:
            a, b = self.log.pop()
            self.p[b] = b
            self.sz[a] -= self.sz[b]


def _data(heights, bounds):
    h = tuple((F(a), F(b)) for a, b in heights)
    if not h:
        raise ValueError("at least one nonroot label")
    rows = []
    for (i, j), (l, u) in bounds.items():
        if not 0 <= i < j < len(h):
            raise ValueError("bounds keys need 0 <= i < j < n")
        l, u = F(l), None if u is None else F(u)
        if l < 0 or (u is not None and u < l):
            raise ValueError("require 0 <= lower <= upper")
        rows.append((i, j, l, u))
    return h, rows


def _failures(n, edges, s, t, q, lo, hi):
    # Make an always forest and one threshold-preserving forest per sign.
    always, grows, shrinks = [], [], []
    for i, j, a, b in edges:
        a, b = a-q[0], b-q[1]
        if b == 0:
            if a > 0:
                always.append((i, j))
            continue
        c = -a/b
        if (b > 0 and c < lo) or (b < 0 and c > hi):
            always.append((i, j))
        elif lo <= c <= hi:
            (grows if b > 0 else shrinks).append((c, i, j))
    u = DSU(n)
    base = [(i, j) for i, j in always if u.union(i, j)]
    if u.find(s) == u.find(t):
        return [(lo, hi, True, True)]
    keep = []
    for sign, src in [(1, grows), (-1, shrinks)]:
        for c, i, j in sorted(src, reverse=(sign < 0)):
            if u.union(i, j):
                keep.append((c, i, j, sign))
        u.restore(len(base))

    x = sorted({lo, hi} | {c for c, _, _, _ in keep})
    idx = {c: 2*k for k, c in enumerate(x)}
    size = 2*len(x)-1
    p = 1 << (size-1).bit_length()
    bucket = [[] for _ in range(2*p)]
    for c, i, j, d in keep:
        a, b = (idx[c]+1, size) if d > 0 else (0, idx[c])
        a += p
        b += p
        while a < b:
            if a & 1:
                bucket[a].append((i, j))
                a += 1
            if b & 1:
                b -= 1
                bucket[b].append((i, j))
            a //= 2
            b //= 2
    bad = [False]*size

    def dfs(k):
        before = len(u.log)
        for i, j in bucket[k]:
            u.union(i, j)
        if k >= p:
            if k-p < size:
                bad[k-p] = u.find(s) == u.find(t)
        else:
            dfs(2*k)
            dfs(2*k+1)
        u.restore(before)

    dfs(1)
    out = []
    a = None
    for k, v in enumerate(bad + [False]):
        if v and a is None:
            a = k
        if not v and a is not None:
            b = k-1
            out.append((x[a//2], x[(b+1)//2], a%2 == 0, b%2 == 0))
            a = None
    return out


def feasible_intervals(heights, bounds, domain):
    """Return sorted maximal closed intervals, including isolated points."""
    h, rows = _data(heights, bounds)
    lo, hi = map(F, domain)
    if lo > hi:
        raise ValueError("domain must be a bounded closed interval")
    edges, tests = [], []
    constraints = list(h)
    for i, j, l, u in rows:
        a, b = h[i]
        c, d = h[j]
        if u is not None:
            edges.append((i, j, (a+c-u)/2, (b+d)/2))
            constraints.extend(((u-a+c, d-b), (u+a-c, b-d)))
        if l > 0:
            q = ((a+c-l)/2, (b+d)/2)
            constraints.append(q)
            tests.append((i, j, q))
    for a, b in constraints:  # clip by a+b*t >= 0
        if b > 0:
            lo = max(lo, -a/b)
        elif b < 0:
            hi = min(hi, -a/b)
        elif a < 0:
            return []
    if lo > hi:
        return []
    bad = []
    for i, j, q in tests:
        bad.extend(_failures(len(h), edges, i, j, q, lo, hi))
    x = sorted({lo, hi} | {v for a, b, _, _ in bad for v in (a,b)})
    idx = {v: 2*k for k, v in enumerate(x)}
    diff = [0]*(2*len(x))
    for a,b,ac,bc in bad:
        diff[idx[a]+int(not ac)] += 1
        diff[idx[b]+int(bc)] -= 1
    out, a, value = [], None, 0
    for k, d in enumerate(diff):
        value += d
        if k < len(diff)-1 and value == 0:
            if a is None:
                a = k
        elif a is not None:
            assert a % 2 == 0 and k % 2 == 1
            out.append((x[a//2], x[(k-1)//2]))
            a = None
    return out


def tree_at(heights, bounds, t):
    """Return (rootID, weightedEdges), or (None, obstruction tuple)."""
    h, rows = _data(heights, bounds)
    t = F(t)
    h = [a+b*t for a,b in h]
    for i,a in enumerate(h):
        if a < 0:
            return None, ("negative_depth", i, a)
    n = len(h)
    edges = []
    for i,j,l,u in rows:
        if u is not None:
            if abs(h[i]-h[j]) > u:
                return None, ("upper_vs_depth_difference", i,j,u)
            w = (h[i]+h[j]-u)/2
            if w > 0:
                edges.append((w,i,j))
    for i,j,l,_ in rows:
        q = (h[i]+h[j]-l)/2
        if q < 0:
            return None, ("lower_vs_depth_sum", i,j,l)
        if l <= 0:
            continue
        adj = [[] for _ in h]
        for w,a,b in edges:
            if w > q:
                adj[a].append(b)
                adj[b].append(a)
        stack, parent = [i], {i:i}
        while stack:
            v = stack.pop()
            for a in adj[v]:
                if a not in parent:
                    parent[a] = v
                    stack.append(a)
        if j in parent:
            path = [j]
            while path[-1] != i:
                path.append(parent[path[-1]])
            return None, ("bottleneck_path", tuple(reversed(path)), q)

    u = DSU(n)
    top, node_depth, out = list(range(n)), h+[F(0)], []
    for w,i,j in sorted(edges, reverse=True):
        a,b = u.find(i),u.find(j)
        if a == b:
            continue
        v = len(node_depth)
        node_depth.append(w)
        out.extend((v, top[k], node_depth[top[k]]-w) for k in (a,b))
        u.union(a,b)
        top[u.find(a)] = v
    for i in range(n):
        if i == u.find(i):
            out.append((n, top[i], node_depth[top[i]]))
    return n, out

"""A289: exact rational cyclic chart for one connected residue block.

Use positive edge gain parameters tau=exp(t), not floating logs. A supplied
nonzero edge (i,j) sets its orientation. The chart handles one block at a
matched pole; it does not infer the full response or fit noisy observations.
"""
from fractions import Fraction as F


def _q(x):
    if isinstance(x, float):
        raise ValueError("exact int, str, or Fraction required")
    return F(x)


def _gauss(M, b):
    U = [row[:] for row in M]
    rhs = list(b)
    pivots = []
    for i in range(len(U)-1):
        p = U[i][i]
        if p <= 0:
            return None
        pivots.append(p)
        for j in range(i+1, len(U)):
            t = U[j][i] / p
            if t:
                for k in range(i+1, len(U)):
                    U[j][k] -= t*U[i][k]
                rhs[j] -= t*rhs[i]
            U[j][i] = F(0)
    if U:
        pivots.append(U[-1][-1])
    return U, rhs, tuple(pivots)


class Chart:
    def __init__(self, diagonal, signed_edges, tree=None):
        self.vertices = tuple(diagonal)
        self.index = {u:i for i,u in enumerate(self.vertices)}
        self.r = tuple(_q(diagonal[u]) for u in self.vertices)
        if not self.r or min(self.r) <= 0:
            raise ValueError("one connected nonzero block with positive diagonal required")
        edges = {}
        lookup = {}
        for (u,v), value in signed_edges.items():
            key = frozenset((u,v))
            if u not in self.index or v not in self.index or u == v or key in lookup:
                raise ValueError("inconsistent or multiple edge")
            p = abs(_q(value))
            if not p:
                raise ValueError("zero edge is not in support")
            edges[u,v] = p
            lookup[key] = (u,v)
        self.edge_abs = edges
        self.lookup = lookup
        components = {u:u for u in self.vertices}

        def root(u):
            while components[u] != u:
                u = components[u]
            return u

        selected = []
        supplied = tree is not None
        candidates = tuple(edges) if tree is None else tuple(
            lookup.get(frozenset(e)) for e in tree)
        for edge in candidates:
            if edge is None:
                raise ValueError("tree uses an edge outside the residue block")
            u, v = edge
            i, j = root(u), root(v)
            if i == j:
                if supplied:
                    raise ValueError("given tree contains cycle or repeated edge")
                continue
            components[i] = j
            selected.append(edge)
        if len(selected) != len(self.vertices)-1:
            raise ValueError("the block or the supplied tree is disconnected")
        st = set(selected)
        self.tree = tuple(selected)
        self.chords = tuple(e for e in edges if e not in st)

    def _gains(self, gains):
        tau = [F(1)] * len(self.chords) if gains is None else [_q(x) for x in gains]
        if len(tau) != len(self.chords) or any(x <= 0 for x in tau):
            raise ValueError("one strictly positive gain per chord")
        return dict(zip(self.chords, tau))

    def matrix(self, gains=None):
        """Comparison matrix at specified gain, in vertex insertion order."""
        g = self._gains(gains)
        n = len(self.r)
        Z = [[F(0)] * n for _ in range(n)]
        for i,x in enumerate(self.r):
            Z[i][i] = x
        for (u,v), p in self.edge_abs.items():
            i, j = self.index[u], self.index[v]
            x = g.get((u,v), F(1))
            Z[i][j], Z[j][i] = -p*x, -p/x
        return Z

    def status(self, gains=None):
        """'interior', 'boundary', or 'outside' by an exact M-matrix test."""
        row = _gauss(self.matrix(gains), [F(0)]*len(self.r))
        if row is None or row[2][-1] < 0:
            return "outside"
        return "interior" if row[2][-1] else "boundary"

    def allocate(self, gains=None, b=None):
        """Endpoint diagonals and vertex slacks; b must vanish on the boundary."""
        gains = None if gains is None else tuple(gains)
        b = {} if b is None else {u:_q(x) for u,x in b.items()}
        if any(u not in self.index or x < 0 for u,x in b.items()):
            raise ValueError("b must be nonnegative and on the given vertices")
        raw = [b.get(u,F(0)) for u in self.vertices]
        row = _gauss(self.matrix(gains), raw)
        if row is None or row[2][-1] < 0:
            raise ValueError("specified gain is outside the feasible domain")
        M, rhs, piv = row
        yes = any(raw)
        if yes != bool(piv[-1]):
            raise ValueError("interior needs nonzero b; boundary requires b=0")
        n = len(self.r)
        h = [F(0)]*n
        h[-1] = rhs[-1]/piv[-1] if piv[-1] else F(1)
        for i in range(n-2,-1,-1):
            h[i] = (rhs[i]-sum(M[i][j]*h[j] for j in range(i+1,n)))/piv[i]
        if min(h) <= 0:
            raise ArithmeticError("strict Perron positivity invariant violated")
        g = self._gains(gains)
        ans = {}
        for (u,v), p in self.edge_abs.items():
            x = g.get((u,v),F(1))*h[self.index[v]]/h[self.index[u]]
            ans[u,v] = p*x,p/x
        return ans, {u:raw[i]/h[i] for i,u in enumerate(self.vertices)}

    def unicycle_sum(self):
        """For a PD one-cycle block, endpoints solve tau + 1/tau = returned s."""
        if len(self.chords) != 1 or self.status() != "interior":
            raise ValueError("requires positive definite comparison and one chord")
        u,v = self.chords[0]
        adj = {i:[] for i in self.vertices}
        for i,j in self.tree:
            adj[i].append(j)
            adj[j].append(i)
        par = {u:None}
        queue = [u]
        for i in queue:
            for j in adj[i]:
                if j not in par:
                    par[j] = i
                    queue.append(j)
        cycle = {v}
        p = self.edge_abs[u,v]
        curr = v
        while curr != u:
            j = par[curr]
            p *= self.edge_abs[self.lookup[frozenset((curr,j))]]
            curr = j
            cycle.add(curr)
        Z = self.matrix()
        comp = [i for i,w in enumerate(self.vertices) if w not in cycle]
        N = [[Z[i][j] for j in comp] for i in comp]
        d0 = F(1)
        for d in _gauss(Z,[F(0)]*len(Z))[2]:
            d0 *= d
        for d in _gauss(N,[F(0)]*len(N))[2]:
            p *= d
        return F(2)+d0/p

"""#765 exact author replay. Run alongside A288; requires SymPy."""
from fractions import Fraction as F
from itertools import product
import importlib.util
from pathlib import Path
import sys
import sympy as sp


def load():
    if "a288" in sys.modules:
        return sys.modules["a288"]
    path = Path(__file__).with_name("t-tool-2026-residue-forest-fibre.py")
    spec = importlib.util.spec_from_file_location("a288", path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


a = load()
z = sp.Symbol("z", positive=True)
Q = sp.Rational


def q(x):
    return F(str(sp.cancel(x)))


def same(A, B):
    return (A-B).applyfunc(sp.cancel) == sp.zeros(*A.shape)


def build(n, blocks):
    """Each block=(ports, positive definite Jacobi A, positive couplings)."""
    S = sp.zeros(n + sum(A.rows for _, A, _ in blocks))
    h = sp.ones(S.rows, 1)
    k = n
    for ports, A, couplings in blocks:
        d = A.rows
        V = sp.zeros(d, n)
        for row, u, beta in zip([0, d-1], ports, couplings):
            V[row, u] = beta
        g = A.inv() * V * sp.ones(n, 1)
        assert A.is_positive_definite and all(sp.simplify(x) > 0 for x in g)
        h[k:k+d, 0] = g
        S[k:k+d, k:k+d] = A
        S[k:k+d, :n] = -V
        S[:n, k:k+d] = -V.T
        for u, r in enumerate(V.T*g):
            S[u, u] += r
        k += d
    assert same(S*h, sp.zeros(S.rows, 1))
    W = sp.zeros(S.rows)
    for i in range(S.rows):
        for j in range(i):
            W[i, j] = W[j, i] = sp.simplify(-S[i, j]*h[i]*h[j])
            assert W[i, j] >= 0
    hi = sp.diag(*[1/x for x in h])
    L = sp.diag(*[sum(W.row(i)) for i in range(W.rows)]) - W
    assert same(S, hi*L*hi)
    phy = (hi*S*sp.diag(*h)).applyfunc(sp.simplify)
    assert all(x.is_Rational for x in phy)
    return S, (z*sp.eye(S.rows) + phy).inv(method="DM")[:n, :n].applyfunc(sp.cancel)


def observed(n, G, poles):
    K = G.inv(method="DM")
    high = ((K-z*sp.eye(n)).applyfunc(lambda x: sp.limit(x, z, sp.oo)))
    T = z*sp.eye(n) + high - K
    table = {}
    recon = sp.zeros(n)
    groups = []
    for lam in poles:
        R = T.applyfunc(lambda x: sp.cancel((z+lam)*x).subs(z, -lam))
        d = {u: q(R[u, u]) for u in range(n)}
        e = {(u, v): q(R[u, v]) for u in range(n) for v in range(u+1, n)
             if R[u, v]}
        table[lam] = (d, e)
        recon += R/(z+lam)
        groups.extend((lam, comp) for comp, flag in a.classify(d, e) if flag == "PD")
    assert same(T, recon)
    return high, table, groups


def glued(n, table, groups, support, b_override=None):
    """Replay inverse Jacobi explicitly for lengths 1/2, not tool dependence."""
    b = {lam: {} for lam in table}
    for (lam, comp), nodes in zip(groups, support):
        assert nodes and set(nodes).issubset(comp)
        for u in nodes:
            b[lam][u] = 1 if b_override is None else b_override[lam][u]
    corridors, tails = {}, {u: [] for u in range(n)}
    for lam, (d, e) in table.items():
        x, t = a.allocate(d, e, b[lam])
        for (u, v), (l, r) in x.items():
            corridors.setdefault((u, v), []).append((Q(lam), Q(l), Q(r), Q(e[u, v])))
        for u, value in t.items():
            if value:
                tails[u].append((Q(lam), Q(value)))
    blocks = []
    for uv, row in corridors.items():
        row.sort()
        if len(row) == 1:
            lam, x, y, p = row[0]
            assert sp.sqrt(x*y) == p
            blocks.append((uv, sp.Matrix([[lam]]), (sp.sqrt(x), sp.sqrt(y))))
        else:
            assert len(row) == 2
            (l, x, y, p1), (r, X, Y, p2) = row
            d1 = (l*x + r*X)/(x+X)
            gamma = sp.sqrt((d1-l)*(r-d1))
            assert sp.simplify(sp.sqrt((x+X)*(y+Y))*gamma) == p1*(r-l) == -p2*(r-l)
            B = sp.Matrix([[d1, -gamma], [-gamma, l+r-d1]])
            blocks.append((uv, B, (sp.sqrt(x+X), sp.sqrt(y+Y))))
    for u, row in tails.items():
        if row:
            (lam, x), = row
            blocks.append(((u,), sp.Matrix([[lam]]), (sp.sqrt(x),)))
    return build(n, blocks), tails


I = sp.Matrix([[1]])
II = sp.Matrix([[2]])
A = sp.Matrix([[Q(3, 2), -Q(1, 2)], [-Q(1, 2), Q(3, 2)]])
two = (1, 1)
one = (1,)

# Both overlap blocks PD, but tau=2 can only belong to 0.
S, G = build(3, [((0, 1), A, two), ((1, 2), I, two), ((0,), II, one), ((2,), I, one)])
hi, table, groups = observed(3, G, (1, 2))
assert S.rows == 8 and hi == S[:3, :3]
assert groups == [(1, (0, 1, 2)), (2, (0, 1))]
res = a.support_fibre([comp for _, comp in groups], {0: 1, 1: 0, 2: 1})
assert res.unique and res.dimension == 0 and res.support == ({2}, {0})
(SR, GR), vals = glued(3, table, groups, res.support)
assert same(G, GR) and vals[0][0][0] == 2 and vals[2][0][0] == 1

# Two distinct discrete points, each with no further continuous freedom.
S, G = build(2, [((0, 1), A, two), ((0,), I, one), ((1,), II, one)])
hi, table, groups = observed(2, G, (1, 2))
assert S.rows == 6 and hi == S[:2, :2]
res = a.support_fibre([comp for _, comp in groups], {0: 1, 1: 1})
assert not res.unique and res.dimension == 0 and set((res.support, res.alternative)) == {
    (frozenset({0}), frozenset({1})), (frozenset({1}), frozenset({0}))}
(M1, G1), v1 = glued(2, table, groups, res.support)
(M2, G2), v2 = glued(2, table, groups, res.alternative)
assert (v1[0][0][0], v2[0][0][0]) in [(1, 2), (2, 1)]
assert same(G1, G) and same(G2, G)

# One continuous parameter; changing it really changes corridor 0--1.
S, G = build(3, [((0, 1), I, two), ((1, 2), I, two), ((0,), I, one), ((2,), I, one)])
hi, table, groups = observed(3, G, (1,))
assert S.rows == 7 and hi == S[:3, :3]
res = a.support_fibre([comp for _, comp in groups], {0: 1, 1: 0, 2: 1})
assert not res.unique and res.alternative is None and res.dimension == 1 and res.support == ({0, 2},)
(T1, F1), _ = glued(3, table, groups, res.support, {1:{0:F(1,4), 2:F(3,4)}})
(T2, F2), _ = glued(3, table, groups, res.support, {1:{0:F(3,4), 2:F(1,4)}})
assert not same(T1, T2) and same(F1, G) and same(F2, G)

# Singular block exactly rigid; malformed PSD and graphs rejected.
D, E = {0:1, 1:4}, {(0,1):-2}
assert a.classify(D, E) == (((0,1), "singular"),)
assert a.allocate(D, E, {}) == ({(0,1):(1,4)}, {0:0, 1:0})
for call in (
    lambda: a.allocate(D, E, {0:1}),
    lambda: a.classify(D, {(0,1):3}),
    lambda: a.classify({0:4, 1:4, 2:4}, {(0,1):1,(1,2):1,(2,0):1}),
):
    try:
        call()
    except ValueError:
        pass
    else:
        raise AssertionError("expected rejection")

# Exact flow feasibility and uniqueness vs exhaustive combinatorial oracle.
count = 0
subsets = (frozenset({0}), frozenset({1}), frozenset({0,1}))
for k in range(4):
    for comps in product(subsets, repeat=k):
        possible = list(product(*[[t for t in subsets if t <= c] for c in comps]))
        for m, n in product(range(4), repeat=2):
            good = [p for p in possible if tuple(sum(v in t for t in p) for v in (0,1)) == (m,n)]
            ans = a.support_fibre(comps, {0:m, 1:n})
            assert (ans is None) == (not good)
            if ans is not None:
                assert ans.support in good and ans.dimension == m+n-k
                assert ans.unique == (ans.dimension == 0 and len(good) == 1)
                if ans.dimension == 0 and not ans.unique:
                    assert ans.alternative in good and ans.alternative != ans.support
            count += 1
assert count == 640
# Multiple labeled tails: one pole with a continuum, or two poles with
# local discrete ambiguity although the modal incidence assignment is unique.
_, G = build(1, [((0,),I,one), ((0,),I,one)])
_, table, groups = observed(1, G, (1,))
mf = a.multi_tail_fibre([comp for _, comp in groups], {0:(1,1)})
assert mf.modal_fibre.dimension == 1 and mf.tail_rows == {0:((0,),(0,))} and not mf.unique
_, Galt = build(1, [((0,),I,(sp.sqrt(Q(1,2)),)), ((0,),I,(sp.sqrt(Q(3,2)),))])
assert same(Galt, G)
_, G = build(1, [((0,),I,one), ((0,),II,one)])
_, table, groups = observed(1, G, (1,2))
mf = a.multi_tail_fibre([comp for _, comp in groups], {0:(1,1)})
assert mf.modal_fibre.unique and mf.modal_fibre.dimension == 0
assert mf.tail_rows == {0:((0,),(1,))} and not mf.unique
_, Galt = build(1, [((0,),II,one), ((0,),I,one)])
assert same(Galt,G)
mf = a.multi_tail_fibre([(0,),(0,)], {0:(2,1)})
assert mf.tail_rows == {0:((0,1),(0,))} and mf.modal_fibre.dimension == 1
assert a.multi_tail_fibre([(0,)], {0:(2,1)}) is None
assert a.multi_tail_fibre([(0,),(0,),(0,),(0,)], {0:(2,1)}) is None
# Closing a corridor cycle breaks the PD-implies-tail rule.
S, G = build(3, [((0,1),I,two), ((1,2),I,two), ((0,2),I,two)])
P = sp.eye(3) + sp.ones(3)
assert S.rows == 6 and P.is_positive_definite and S[:3,:3] == 4*sp.eye(3)
assert same(G.inv(method="DM"), (z+4)*sp.eye(3)-P/(z+1))
print("PASS #765/A288: exact 8-point rigid, 6-point discrete, 7-point continuous, multi-tail and cycle checks; 640 quota checks.")

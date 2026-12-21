"""#766 author replay: use SymPy and adjacent independent A289 file."""
from fractions import Fraction as F
import importlib.util
from pathlib import Path
import sys
import sympy as sp


def load():
    if "a289" in sys.modules:
        return sys.modules["a289"]
    path = Path(__file__).with_name("t-tool-2026-residue-cycle-convex-fibre.py")
    spec = importlib.util.spec_from_file_location("a289", path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


a = load()
z = sp.Symbol("z", positive=True)
Q = sp.Rational


def equal(A,B):
    return (A-B).applyfunc(sp.cancel) == sp.zeros(*A.shape)


def build(diag, ends, tails):
    """Actual thermal network: one hidden point per corridor or nonzero tail."""
    n = len(diag)
    N = n+len(ends)+sum(t>0 for t in tails.values())
    S = sp.zeros(N)
    h = sp.ones(N,1)
    R = sp.diag(*map(Q, diag.values()))
    edge_table = list(ends.items())+[((u,), (t,)) for u,t in tails.items() if t]
    for w,(ports,x) in enumerate(edge_table,n):
        beta = tuple(sp.sqrt(Q(y)) for y in x)
        S[w,w] = 1
        h[w] = sum(beta)
        for i,c in zip(ports,beta):
            S[i,w] = S[w,i] = -c
            S[i,i] += c*h[w]
        if len(ports) == 2:
            u,v = ports
            p = sp.simplify(beta[0]*beta[1])
            R[u,v] = R[v,u] = p
    for u in diag:
        expect = sum(ends[e][e.index(u)] for e in ends if u in e) + tails[u]
        assert Q(expect) == R[u,u]
    assert equal(S*h,sp.zeros(N,1))
    W = sp.zeros(N)
    for u in range(N):
        for v in range(u):
            W[u,v] = W[v,u] = sp.simplify(-S[u,v]*h[u]*h[v])
            assert W[u,v] >= 0
    L = sp.diag(*[sum(W.row(i)) for i in range(N)])-W
    H = sp.diag(*h)
    Hinv = sp.diag(*[1/x for x in h])
    assert equal(S,Hinv*L*Hinv)
    B = (Hinv*S*H).applyfunc(sp.simplify)
    assert all(x.is_Rational for x in B)
    G = (z*sp.eye(N)+B).inv(method="DM")[:n,:n]
    expected = z*sp.eye(n)+sp.diag(*(R*sp.ones(n,1)))-R/(z+1)
    assert equal(G.inv(method="DM"),expected)
    return S,G


p3 = {(0,1):1,(1,2):1,(2,0):1}
st3 = [(0,1),(1,2)]
d = dict.fromkeys(range(3),F(5,2))
C = a.Chart(d,p3,st3)
assert C.chords == ((2,0),) and C.unicycle_sum() == F(65,8)
assert C.status() == "interior" and C.status((F(1,9),)) == C.status((9,)) == "outside"
x1,s1 = C.allocate((8,))
x2,s2 = C.allocate((F(1,8),))
assert set(x1.values()) == {(2,F(1,2))} and set(x2.values()) == {(F(1,2),2)}
assert not any(s1.values()) and not any(s2.values())
S1,G1 = build(d,x1,s1)
S2,G2 = build(d,x2,s2)
assert S1.rows == S2.rows == 6 and not equal(S1,S2) and equal(G1,G2)

# A nonempty prescribed tail support uses only the strict interior.
for tau in (1,2):
    x,s = C.allocate((tau,),{0:1})
    assert s[0]>0 and not s[1] and not s[2]
    S,G = build(d,x,s)
    assert S.rows == 7 and equal(G,G1)

# Original #765 ring counter: R is PD but comparison is singular.
d0 = dict.fromkeys(range(3),2)
C0 = a.Chart(d0,p3,st3)
assert C0.status() == "boundary" and C0.status((2,)) == "outside"
x,s = C0.allocate()
assert set(x.values()) == {(1,1)} and not any(s.values())
S,G = build(d0,x,s)
assert (sp.eye(3)+sp.ones(3)).is_positive_definite and S.rows == 6
assert a.Chart(dict.fromkeys(range(3),F(3,2)),p3,st3).status() == "outside"

# The off-cycle determinant factor matters, but cancels correctly in this test:
# attach edge 0--3 with p=1,r_3=2, and add 1/2 to r_0.
branch = a.Chart({**d,0:3,3:2},{**p3,(0,3):1},st3+[(0,3)])
assert branch.unicycle_sum() == F(65,8) and branch.status((8,)) == "boundary"

# Two cycles sharing a vertex: prove the exact scalar chart by independent
# symbolic determinant, and verify four exact physically distinct axis points.
p5 = {**p3,(0,3):1,(3,4):1,(4,0):1}
st5 = st3+[(0,3),(3,4)]
d5 = {0:F(23,6),**{i:F(5,2) for i in range(1,5)}}
C5 = a.Chart(d5,p5,st5)
assert C5.chords == ((2,0),(4,0))
u,v = sp.symbols("u v", positive=True)
M = sp.Matrix(C5.matrix())
for (i,j),t in zip(C5.chords,(u,v)):
    M[i,j] *= t
    M[j,i] /= t
assert sp.cancel(M.det()-Q(21,4)*(Q(81,8)-u-1/u-v-1/v)) == 0
assert C5.status() == "interior"
assert C5.status((9,1)) == "outside"
outs = []
for tau in ((8,1),(F(1,8),1),(1,8),(1,F(1,8))):
    assert C5.status(tau) == "boundary"
    ends,tails = C5.allocate(tau)
    assert not any(tails.values())
    S,G = build(d5,ends,tails)
    assert S.rows == 11
    assert all(not equal(S,oldS) and equal(G,oldG) for oldS,oldG in outs)
    outs.append((S,G))

# Rejections are deliberate, not approximate algebra failures.
calls = (lambda: C5.allocate((1,1)), lambda: C5.allocate((8,1),{0:1}),
         lambda: C5.allocate((9,1)), lambda: a.Chart(d,p3,list(p3)))
for f in calls:
    try:
        f()
    except ValueError:
        pass
    else:
        raise AssertionError("expected exact rejection")
print("PASS #766/A289: exact 6-ring pair, singular ring, interior tails, branch factor, four 11-point equal responses.")

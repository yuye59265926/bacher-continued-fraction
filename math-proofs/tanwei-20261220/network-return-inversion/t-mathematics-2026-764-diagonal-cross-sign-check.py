"""Author replay for #764. Python 3.10+; SymPy for independent physical models."""
from fractions import Fraction as F
import importlib.util
from pathlib import Path
import sys
import sympy as sp


def load():
    if "a287" in sys.modules:
        return sys.modules["a287"]
    path = Path(__file__).with_name("t-tool-2026-diagonal-cross-sign.py")
    spec = importlib.util.spec_from_file_location("a287", path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


def rational(x):
    return sp.Rational(x.numerator, x.denominator)


def matrix_eq(A, B):
    return (A - B).applyfunc(sp.simplify) == sp.zeros(*A.shape)


def laplacian(weights):
    return sp.diag(*[sum(weights.row(i)) for i in range(weights.rows)]) - weights


a = load()
z = sp.Symbol("z", positive=True)
poles = (0, 1, 4, 9)
D = sp.diag(*poles)
v0 = sp.ones(4, 1) / 2
V = sp.GramSchmidt([D**k * v0 for k in range(4)], orthonormal=True)
U = sp.Matrix.hstack(*[(-1)**k * v for k, v in enumerate(V)])
J = (U.T * D * U).applyfunc(sp.simplify)
h = U.row(0).T
assert matrix_eq(J * h, sp.zeros(4, 1)) and all(v > 0 for v in h)
W = sp.zeros(4)
for i in range(4):
    for j in range(i+1, 4):
        if j == i+1:
            assert J[i, j] < 0
            W[i, j] = W[j, i] = sp.simplify(-J[i, j] * h[i] * h[j])
        else:
            assert J[i, j] == 0
Hi = sp.diag(*[1/u for u in h])
assert matrix_eq(J, Hi * laplacian(W) * Hi)
B = (Hi * J * sp.diag(*h)).applyfunc(sp.simplify)
assert all(x.is_Rational for x in B)
R = sp.diag(*h) * (z * sp.eye(4) + B).inv(method='DM') * Hi
u = [F(1, 4)] * 4
v = [F(x, 196) for x in (49, 25, 1, 121)]
c = [F(x, 28) for x in (7, 5, -1, -11)]
spectral = lambda p, r: sum(rational(x) / (z+y) for x, y in zip(r, p))
for i, table in enumerate((u, v)):
    assert sp.cancel(R[i, i] - spectral(poles, table)) == 0
info = a.from_diagonals(poles, u, v)
assert info.fits == 1 and info.witnesses == ((1, 1, -1, -1),)
assert info.second_residual == F(1, 14)
assert sp.cancel(R[0, 1] - spectral(poles, c)) == 0
q = [abs(x) for x in c]
eta = F(1, 560)
q_tilde = [q[0] + eta] + q[1:]
noisy = a.probe(poles, q_tilde, window=eta)
assert noisy.fits == 1 and noisy.witnesses == info.witnesses
assert a.cross_at(poles, q, info.witnesses[0], 1) == R[0, 1].subs(z, 1)
assert a.cross_at(poles, q_tilde, info.witnesses[0], 1) - R[0, 1].subs(z, 1) == eta
assert a.probe(poles, q, distance_lower=2).fits == 0

# Four point true failure with same complete labeled data and spectrum.
Q = sp.Matrix([[1, 1, 1, 1], [1, 1, -1, -1],
               [1, -1, 1, -1], [1, -1, -1, 1]]) / 2
e1, e2 = (0, 3, 4, 5), (0, 4, 3, 5)
M1, M2 = [Q * sp.diag(*ep) * Q.T for ep in (e1, e2)]
N = []
for M in (M1, M2):
    assert all(sum(M.row(i)) == 0 for i in range(4))
    assert set(M[i, j] for i in range(4) for j in range(i)) == {
        -sp.Rational(1, 2), -sp.Integer(1), -sp.Rational(3, 2)}
    Ri = (z * sp.eye(4) + M).inv()
    assert all(sp.cancel(Ri[i, i] - spectral(e1, u)) == 0 for i in range(4))
    N.append(Ri[0, 1])
assert (N[0]-N[1]).subs(z, 1) == sp.Rational(1, 40)
ambiguous = a.from_diagonals(e1, u, u)
assert ambiguous.fits == 3 and ambiguous.best_residual == ambiguous.second_residual == 0

# Independent unit path: adjacent pair, one full five-pole row, the other
# three poles. Shared rather than full size gives the deterministic criterion.
W5 = sp.zeros(5)
for i in range(4):
    W5[i, i+1] = W5[i+1, i] = 1
R5 = (z * sp.eye(5) + laplacian(W5)).inv()
pa, pb = [sp.Poly(sp.fraction(sp.cancel(R5[i, i]))[1], z) for i in (1, 2)]
assert pa.degree() == 5 and pb.degree() == 3 and pa.rem(pb).is_zero
assert pa.monic().as_expr() == z**5 + 8*z**4 + 21*z**3 + 20*z**2 + 5*z
assert pb.monic().as_expr() == z**3 + 5*z**2 + 5*z
# Code's rational zero padding via a different real unit path (three points).
three = a.from_diagonals((0, 1, 3), (F(1, 3), F(1, 2), F(1, 6)),
                        (F(1, 3), F(0), F(2, 3)))
assert three.fits == 1 and three.witnesses == ((1, 0, -1),)
print("PASS #764/A287: 4-path margin 1/14, error window; K4 ambiguity 3, delta 1/40; 5-path supports 5/3.")

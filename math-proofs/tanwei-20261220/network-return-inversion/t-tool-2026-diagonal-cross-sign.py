"""A287: bounded sign certificate for two normalized heat-return spectral rows.

Exact Fraction data, at most 18 shared poles. This is not a fit of noisy
moments, and a surviving row need not realize a particular unknown graph.
In the noisy interface, zeros must be certified outside the shared support.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import product
from math import isqrt


@dataclass(frozen=True)
class Certificate:
    fits: int
    witnesses: tuple          # at most two complete sign vectors; zeros off support
    best_residual: F
    second_residual: F | None  # among distinct signs, including ties


def _fractions(xs):
    xs = tuple(xs)
    if any(isinstance(x, float) for x in xs):
        raise ValueError("use exact int, str, or Fraction, not float")
    return tuple(F(x) for x in xs)


def _sqrtq(x):
    p, q = isqrt(x.numerator), isqrt(x.denominator)
    if p * p != x.numerator or q * q != x.denominator:
        raise ValueError("nonrational product square root; outside this implementation")
    return F(p, q)


def from_diagonals(poles, row_a, row_b, distance_lower=1):
    """Exact simple spectrum; fill an invisible endpoint pole by residue 0."""
    lam, a, b = map(_fractions, (poles, row_a, row_b))
    if len(a) != len(lam) or len(b) != len(lam):
        raise ValueError("shape mismatch")
    if not a or min(a + b) < 0 or sum(a) != 1 or sum(b) != 1:
        raise ValueError("expected nonnegative normalized diagonal residues")
    return probe(lam, tuple(_sqrtq(x * y) for x, y in zip(a, b)), distance_lower)


def probe(poles, q, distance_lower=1, window=0):
    """Exact poles; enumerate signals with moment residual <= window.

    Poles ordered as eigenvalues 0=lambda_0<..., not complex poles -lambda_i.
    q is a magnitude table and every zero entry must be a certified true zero.
    With approximate q and certified sum(abs(q_tilde-q)) <= window, exactly
    one fit certifies the unique true sign vector under the model assumptions.
    The distance lower bound must hold for every candidate under comparison.
    """
    lam, q = map(_fractions, (poles, q))
    (window,) = _fractions([window])
    if len(lam) < 2 or len(lam) != len(q) or lam[0] != 0:
        raise ValueError("expected matching tables, with at least two poles and first pole 0")
    if not all(x < y for x, y in zip(lam, lam[1:])):
        raise ValueError("the real eigenvalues must be strictly increasing")
    if min(q) < 0 or q[0] <= 0 or window < 0:
        raise ValueError("invalid magnitudes, anchor, or window")
    d = distance_lower
    if not isinstance(d, int) or not (1 <= d < len(lam)):
        raise ValueError("distance bound outside the simple n-pole model")
    idx = [i for i, x in enumerate(q) if x]
    if len(idx) > 18:
        raise ValueError("A287 finite spectral table limit is 18 shared poles")
    rows = [[q[i] if k == 0 else q[i] * (lam[i] / lam[-1]) ** k for i in idx]
            for k in range(d)]
    best, second = None, None
    fits, show = 0, []
    for rest in product((1, -1), repeat=len(idx)-1):
        signs = (1,) + rest
        residual = max(abs(sum(s * a for s, a in zip(signs, row))) for row in rows)
        if best is None or residual < best:
            best, second = residual, best
        elif second is None or residual < second:
            second = residual
        if residual <= window:
            fits += 1
            if len(show) < 2:
                full = [0] * len(lam)
                for i, s in zip(idx, signs):
                    full[i] = s
                show.append(tuple(full))
    return Certificate(fits, tuple(show), best, second)


def cross_at(poles, q, signs, z):
    """Evaluate the normalized cross resolvent from a fitted sign row, z>0."""
    lam, q, signs = map(_fractions, (poles, q, signs))
    (z,) = _fractions([z])
    if not lam or len(lam) != len(q) or len(q) != len(signs) or min(lam) < 0 or z <= 0:
        raise ValueError("shape or positivity error")
    if min(q) < 0 or any((s == 0 if x else s != 0) or s not in (-1, 0, 1)
                        for x, s in zip(q, signs)):
        raise ValueError("invalid supported sign row")
    return sum((s * x / (z + t) for t, x, s in zip(lam, q, signs)), F(0))

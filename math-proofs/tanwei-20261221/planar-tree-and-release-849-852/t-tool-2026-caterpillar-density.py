"""Exact certificates for the planar unit honeycomb caterpillar, #851/A374.

Use coordinates (z,y) for Euclidean (sqrt(3)*z/2,y).
Radius is measured before expansion: an accepted placement at radius r
gives a unit-edge placement after all points are divided by r.
No numerical optimization and no third-party dependencies.
"""
from fractions import Fraction as F

H2 = F(3, 4)
R2 = F(7, 9)
DELTA = F(1, 10**6)


def dist2(a, b):
    return H2 * (a[0] - b[0])**2 + (a[1] - b[1])**2


def anchor(i):
    return (F(i), F(i % 2, 2))


def leaf(i):
    return (F(i), F(3, 2) if i % 2 else F(-1))


def edge_squares(n, pinned, pts):
    """Squares of all physical edges; free leaves at offset (0,1/2)."""
    if set(pts) != set(range(n)) or not set(pinned) <= set(pts):
        raise ValueError("mismatched inventory")
    path = [anchor(-1)] + [pts[i] for i in range(n)] + [anchor(n)]
    return ([dist2(a, b) for a, b in zip(path, path[1:])]
            + [dist2(pts[i], leaf(i)) if i in pinned else F(1, 4)
               for i in range(n)])


def plateau_layout(n):
    """n>=78: explicit radius sqrt(7)/3. Return frozen leaf indices, parents."""
    if n < 78:
        raise ValueError("construction needs n >= 78")
    p = n // 39 - 1
    pts, pinned = {}, set()

    def run(l, r, parity):
        assert r - l >= 38
        y = F(2, 3) if parity else F(-1, 6)
        for i in range(l, r + 1):
            a = (F(i) - F(1, 3) + F(2 * (i - l), 3 * (r - l)), y)
            if i in pts:
                assert a == pts[i]
            pts[i] = a
            if i % 2 == parity:
                pinned.add(i)

    run(0, 38, 0)
    for j in range(p - 1):
        e = 39 * (j + 1)
        run(e, e + 38, e % 2)
    e = 39 * p
    run(e, n - 1, e % 2)
    assert max(edge_squares(n, pinned, pts)) == R2
    return frozenset(pinned), pts


def half_layout(n):
    """Keep all even leaves; explicit finite r <= h(1+1/(n-1))."""
    if n < 2:
        raise ValueError("construction needs n >= 2")
    pts = {i: (F(i) - F(1, 2) + F(i, n - 1), F(-1, 4)) for i in range(n)}
    pinned = frozenset(range(0, n, 2))
    assert max(edge_squares(n, pinned, pts)) <= H2 * (1 + F(1, n - 1))**2
    return pinned, pts


def small_gap_obstruction(n, pinned):
    """A triple or too close consecutive pair-starts rules out r<=r0+DELTA.

    None means this check found no obstruction, not a feasibility decision.
    """
    q = set(pinned)
    if n < 1 or not q <= set(range(n)):
        raise ValueError("invalid pinned indices")
    starts = [i for i in sorted(q) if i + 1 in q]
    for a, b in zip(starts, starts[1:]):
        if b == a + 1:
            return ("consecutive-three", a, a + 1, a + 2)
        g = b - a - 1
        if g % 2 == 0 and g <= 36:
            return ("short-even-gap", a, b, g)
    return None


def budget_obstruction(n, releases):
    """Return a certified lower-bound label, not a complete solver."""
    if n < 1 or not 0 <= releases <= n:
        raise ValueError("invalid budget")
    if releases < F(19 * n, 39) - F(3, 2):
        return "strictly above r0+DELTA"
    if releases < n // 2:
        return "at least r0"
    return "at least h"

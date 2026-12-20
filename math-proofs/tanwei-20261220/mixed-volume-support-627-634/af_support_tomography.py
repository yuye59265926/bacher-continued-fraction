"""Exact local support tests for mixed-wedge AF (#631). Python 3 stdlib.

Input vectors have rational real coordinates, over Q/R (or as real
vectors in C, with rational real test normals).  The subspaces API assumes
the entire projective subspace is present, not just the supplied basis.
No test of infinite support, of an unknown closure, or of spectral inversion.
"""
from fractions import Fraction as Q
from itertools import combinations


def linear_rank(vectors):
    """Rank of rows by exact pivot elimination."""
    rows = [list(map(Q, v)) for v in vectors]
    if not rows:
        return 0
    width = len(rows[0])
    if any(len(v) != width for v in rows):
        raise ValueError("ambient dimensions differ")
    i = 0
    for j in range(width):
        p = next((h for h in range(i, len(rows)) if rows[h][j]), None)
        if p is None:
            continue
        rows[i], rows[p] = rows[p], rows[i]
        a = rows[i][j]
        for h in range(i + 1, len(rows)):
            if rows[h][j]:
                b = rows[h][j] / a
                rows[h] = [x - b*y for x, y in zip(rows[h], rows[i])]
        i += 1
        if i == len(rows):
            break
    return i


def rank_profile(slots, slack=2):
    """List (slot-index tuple, rank, required rank) for failed inequalities."""
    slots = tuple(tuple(tuple(v) for v in s) for s in slots)
    if slack < 0:
        raise ValueError("slack must be nonnegative")
    out = []
    for size in range(1, len(slots) + 1):
        for J in combinations(range(len(slots)), size):
            r = linear_rank(v for i in J for v in slots[i])
            if r < size + slack:
                out.append((J, r, size + slack))
    return out


def independent_representatives(slots):
    """Exact rainbow using one candidate from each finite slot; None if absent."""
    slots = tuple(tuple(tuple(map(Q, v)) for v in s) for s in slots)

    def visit(prefix, i):
        if i == len(slots):
            return prefix
        for v in slots[i]:
            candidate = prefix + (v,)
            if linear_rank(candidate) == i + 1:
                ans = visit(candidate, i + 1)
                if ans is not None:
                    return ans
        return None
    return visit((), 0)


def hyperplane_witness(slots, normal, *, full_subspaces=False):
    """Test literal membership, not closure, via exact perpendicular representatives.

    If full_subspaces is False, slots consist of the finite actual support
    directions, with arbitrary nonzero rational representatives.  If True, each
    list spans a subspace whose whole projectivization is present.
    """
    normal = tuple(map(Q, normal))
    if not any(normal):
        raise ValueError("normal must be nonzero")
    filtered = []
    for s in slots:
        s = tuple(tuple(map(Q, v)) for v in s)
        if any(len(v) != len(normal) for v in s):
            raise ValueError("ambient dimensions differ")
        c = tuple(sum(x*y for x, y in zip(v, normal)) for v in s)
        p = next((j for j, cj in enumerate(c) if cj), None)
        if p is None:
            filtered.append(s)
        elif not full_subspaces:
            filtered.append(tuple(v for v, cj in zip(s, c) if not cj))
        else:
            filtered.append(tuple(tuple(c[p]*x-c[j]*y for x, y in zip(v, s[p]))
                                  for j, v in enumerate(s) if j != p))
    return independent_representatives(filtered)

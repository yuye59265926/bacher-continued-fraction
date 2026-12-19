"""Compile finite simplicial links into compact diagonal weighted-LS models.

Python 3, stdlib only. Public filename: pareto_link_compiler.py.
Example:
    python pareto_link_compiler.py --demo
    echo '{"vertices":3,"facets":[[0],[1],[2]]}' | python pareto_link_compiler.py
JSON vertices are 0-based. Output specifies A=I, b=-1, box [-1,1],
and a list of additional inequalities row*x >= 0. The link at x=0
of the positive-weight fit set is homotopy equivalent to the input.
Exponential output in the vertex count is possible. Certificates
are not a membership test for a general cone or optimizer.
"""
from fractions import Fraction as Q
import argparse
import json
import sys


def _support(m, facet):
    s = 0
    for i in facet:
        if type(i) is not int or not 0 <= i < m:
            raise ValueError('invalid vertex index')
        s |= 1 << i
    return s


def compile_link(vertices, facets):
    """Return the compact regression instance as portable exact integers."""
    if type(vertices) is not int or vertices < 1:
        raise ValueError('vertices must be a positive integer')
    m = vertices
    facets = tuple(_support(m, facet) for facet in facets)
    if (1 << m)-1 in facets:
        m += 1  # Make a full input simplex a proper face.
    full = (1 << m)-1
    masks = [full] + [s for s in range(1, full)
                      if all(s & ~facet for facet in facets)]
    return {'dimension': m, 'design': 'identity', 'response': [-1]*m,
            'box': [-1, 1], 'rows_ge_zero':
            [[int(bool(s & (1 << i))) for i in range(m)] for s in masks]}


def face_separator(instance, support):
    """Return integer d with row*d>=0 for all rows, d_i=-1 on face;
    return None for a face meeting the zero-fiber cone; empty face rejected.
    This exact test uses the compiler's nonnegative 0/1 representation.
    """
    m = instance['dimension']
    face = set(support)
    mask = _support(m, face)
    if not mask:
        raise ValueError('empty face has no simplex points')
    for row in instance['rows_ge_zero']:
        if all(not z or i in face for i, z in enumerate(row)):
            return None
    return tuple(-1 if i in face else len(face) for i in range(m))


def radial_face_exit(center, point):
    """Exact boundary exit along center -> point in their simplex face.

    Arguments can be integers, Fraction, or rational strings. The point
    must be different from the center, and its support must be contained in
    the center's. If center is in a convex obstacle and point is outside it,
    the segment from point to this exit misses that obstacle.
    """
    c, x = tuple(map(Q, center)), tuple(map(Q, point))
    if (len(c) != len(x) or c == x or sum(c) != 1 or sum(x) != 1
            or any(a < 0 or b < 0 or (not a and b) for a,b in zip(c,x))):
        raise ValueError('invalid simplex ray')
    t = min(a/(a-b) for a,b in zip(c,x) if b < a)
    return tuple(a+t*(b-a) for a,b in zip(c,x))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--demo', action='store_true')
    a = p.parse_args()
    data = {'vertices': 3, 'facets': [[0], [1], [2]]} if a.demo else json.load(sys.stdin)
    print(json.dumps(compile_link(data['vertices'], data['facets']), sort_keys=True))


if __name__ == '__main__':
    main()

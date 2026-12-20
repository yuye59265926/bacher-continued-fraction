"""Author replay for #631 / A154; Python stdlib, no data files."""
from fractions import Fraction as Q
from itertools import combinations, product
from random import Random
from af_support_tomography import (linear_rank, rank_profile,
                                   independent_representatives, hyperplane_witness)


def axes(d):
    return [tuple(int(i == j) for i in range(d)) for j in range(d)]


def dot(x, y):
    return sum(a*b for a,b in zip(x,y))


def det(A):
    if len(A) == 0:
        return 1
    return sum((-1)**i * x * det([row[:i]+row[i+1:] for row in A[1:]])
               for i,x in enumerate(A[0]))


def wedge2(rows):
    return det([tuple(dot(x,y) for y in rows) for x in rows])


def verify():
    rng = Random(631)
    hall_count = 0
    for d in range(2, 7):
        for n in range(1, d+1):
            for _ in range(12):
                s = [[tuple(rng.randrange(-1,2) for _ in range(d))
                      for _ in range(rng.randrange(1,4))] for i in range(n)]
                hall = (rank_profile(s, 0) == [])
                # Compare to raw determinant (not pivot rank or DFS).
                raw = any(wedge2(z) > 0 for z in product(*s))
                assert hall == raw == (independent_representatives(s) is not None)
                hall_count += 1

    # Proper relative-full support: three 3-spaces, exact supercriticality,
    # literal membership may miss a normal even though closure covers it.
    a,b,c,d,e = axes(5)
    slots = [(a,b,v) for v in (c,d,e)]
    assert rank_profile(slots) == []
    assert hyperplane_witness(slots, (0,0,1,1,1), full_subspaces=True) is None
    checks = 0
    for j in range(1, 45):
        y = (Q(1,j),0,1,1,1)
        witness = hyperplane_witness(slots, y, full_subspaces=True)
        assert witness is not None and all(dot(x,y) == 0 for x in witness)
        assert wedge2(witness) > 0
        checks += 1
    # Same nominal three-dimensional spans, but finite measured directions.
    assert hyperplane_witness(slots, (1,1,1,1,1)) is None
    assert hyperplane_witness(slots, (1,1,1,1,1), full_subspaces=True) is not None

    # Check the local anchor Rado certificate after fixing any z in an axis slot.
    # Trying all subfamilies for this small model exercises repeated current slot.
    anchors = 0
    for s in (slots, [tuple(axes(7)[:6]) for _ in range(4)]):
        assert not rank_profile(s)
        for i, support in enumerate(s):
            for z in support:
                other = [t for j,t in enumerate(s) if i != j]
                remaining = [support, support] + other
                projected = [[tuple(a-dot(x,z)*b for a,b in zip(x,z))
                              for x in t] for t in remaining]
                assert not rank_profile(projected,0)
                w = independent_representatives(projected)
                assert w is not None and wedge2((z,)+w) > 0
                anchors += 1

    # Critical versus tight: use exact integer axis wedge, valid for any alpha>0.
    # Common (k-1)-space: all proper rank tests pass, rank only drops at full J,
    # and the normalized unequal profiles still have positive, identical B.
    degeneracies = 0
    for k in range(3,8):
        n = k+1
        ref = tuple(range(k-1))
        c = [tuple(axes(n)[j] for j in ref)]*(k-2)
        assert rank_profile(c) == [(tuple(range(k-2)), k-1, k)]
        W = [[sum(len({x,y,*z}) == k for z in product(ref,repeat=k-2))
               for y in range(n)] for x in range(n)]
        assert W[0] == W[1]
        for x in ref:
            for y in range(n):
                assert bool(W[x][y]) == (y not in ref)
        nu = [Q(1,n)]*n
        mu = list(nu)
        mu[0] += Q(1,2*n)
        mu[1] -= Q(1,2*n)
        def B(p,q):
            return sum(p[i]*q[j]*W[i][j] for i in range(n) for j in range(n))/len(ref)**(k-2)
        assert mu != nu and 0 < B(nu,nu) == B(mu,nu) == B(mu,mu)
        degeneracies += 1
    return hall_count,checks,anchors,degeneracies

if __name__ == "__main__":
    print("author replay: Hall, nearby covered normals, anchors, critical blocks =", verify())

"""Author replay: exact Gaussian coefficient moments, budgets and controls."""
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import factorial, prod
from random import Random
from dpp_gaussian_transfer import (modal_graph_budget, count_law, elementary,
    projection_slice_affinity_sq, affinity_overlap_certificate, exp_upper)


def parity(items):
    return (-1)**sum(x > y for i,x in enumerate(items) for y in items[i+1:])


def determinant(M):
    return sum(parity(p)*prod(M[i][p[i]] for i in range(len(M)))
               for p in permutations(range(len(M))))


def square_moment(poly):
    return sum(v*v*prod(factorial(k.count(j)) for j in set(k))
               for k,v in poly.items())


def times(left,right):
    out = {}
    for x,a in left.items():
        for y,b in right.items():
            k = tuple(sorted(x+y))
            out[k] = out.get(k,Q(0)) + a*b
    return out


def graphs():
    # A rational orthogonal site change and exact spectral odds square roots.
    U = tuple(tuple(Q(x,2) for x in row) for row in
        ((1,1,1,1),(1,1,-1,-1),(1,-1,1,-1),(1,-1,-1,1)))
    cases = 0
    for r,m in ((0,2),(1,1),(1,2),(1,3),(2,2),(2,3),(3,3),(3,4),(4,4)):
        n, d = 4, m-r
        roots = (Q(2),Q(3),Q(4),Q(5))[:r]+(Q(1,2),Q(1,3),Q(1,4),Q(1,5))[:4-r]
        odds = [z*z for z in roots]
        lam = [L/(1+L) for L in odds]
        practical = modal_graph_budget(lam,m,radius_sq=1)
        p0 = practical["modal_mass"]
        tall = [[{} for _ in range(m)] for _ in range(n)]
        for i in range(r):
            tall[i][i] = {():Q(1)}
        for j in range(r,n):
            for i in range(m):
                tall[j][i] = {(j*m+i,):roots[j]/(roots[i] if i < r else 1)}
        site = [[{} for _ in range(m)] for _ in range(n)]
        for s,p in product(range(n),range(m)):
            for i in range(n):
                for k,v in tall[i][p].items():
                    site[s][p][k] = site[s][p].get(k,Q(0))+U[s][i]*v
        sums, count = {}, Q(0)
        for S in combinations(range(n),m):
            poly = {}
            for p in permutations(range(m)):
                term = {():Q(parity(p))}
                for i,s in enumerate(S):
                    term = times(term,site[s][p[i]])
                for k,a in term.items():
                    poly[k] = poly.get(k,Q(0))+a
            for q in range(d,m+1):
                level = {k:a for k,a in poly.items() if len(k)==q and a}
                actual = square_moment(level)
                expected = Q(0)
                for J in combinations(range(n),m):
                    if sum(j>=r for j in J)!=q:
                        continue
                    w = prod(odds[j] for j in J if j>=r)/prod(odds[j] for j in range(r) if j not in J)
                    W = tuple(tuple(U[s][j] for j in J) for s in S)
                    expected += factorial(q)*w*determinant(W)**2
                assert actual == expected
                assert square_moment(times(level,level)) <= 4**q*actual**2
                count += p0*actual/factorial(q)
                sums[q] = sums.get(q,Q(0))+actual
                cases += 1
        assert count == count_law(lam)[m]
        assert all(sums[q] == v for q,v in practical["moment_by_degree"])
    return cases


def verify():
    raw = graphs()
    rng = Random(632)
    counts = certs = 0
    for n in range(1,10):
        for _ in range(12):
            lam = [Q(rng.randrange(1,16),16) for _ in range(n)]
            mass = count_law(lam)
            for m in range(n+1):
                st = modal_graph_budget(lam,m)
                assert st["selected_mass"] == mass[m]
                assert st["excess"] >= 0
                assert st["variance"] <= st["minority"] <= 2*st["variance"]
                a,b = st["inv_high_odds"],st["low_odds"]
                r2,d = st["radius_sq"],st["excess"]
                assert st["graph_moment"] <= (r2*b)**d*exp_upper(r2*a*b)
                # Deliberately tiny supplied projection cap exercises the transfer
                # arithmetic without requiring a large binomial input.
                cert = affinity_overlap_certificate(Q(1,10**18),lam,m)
                assert cert["affinity_sq"] <= mass[m]
                assert cert["overlap_sq"] <= mass[m]**2
                counts += 1
            for m in range(n+1):
                b = projection_slice_affinity_sq(n,m)
                assert 0 < b <= 1 and b == projection_slice_affinity_sq(n,n-m)
                certs += 1
    assert count_law((0,1,Q(1,2))) == (0,Q(1,2),Q(1,2),0)
    assert projection_slice_affinity_sq(200,20) < 1
    assert elementary((0,Q(1,2),1)) == (1,Q(3,2),Q(1,2),0)
    # Unconditional iid is not uniform slice, but its conditional law is.
    mass = count_law([Q(1,2)]*4)[2]
    assert mass == Q(3,8)
    # Uniform target diagonal case: all size-2 exact pattern masses coincide.
    qpattern = Q(1,2)**4
    assert 6*qpattern == mass and mass < 1
    return raw,counts,certs

if __name__ == "__main__":
    print("author replay: exact site coefficients, modal budgets, projection bounds =",verify())

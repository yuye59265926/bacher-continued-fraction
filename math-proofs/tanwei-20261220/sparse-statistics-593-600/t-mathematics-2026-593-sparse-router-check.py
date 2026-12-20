"""Author replay for #593/A116. Save companion tool as sparse_router.py."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import comb
import random

from sparse_router import assemble, defect, project, split_values, tv


def test_cert(run, s, tab, eps):
    w = project(run.answer, tuple(range(run.n)), s)
    r = len(run.leaves)
    out = 0
    for v in tab:
        cert = run.certify_atom(s, v)
        for key in ("lift_errors", "drop_errors"):
            assert all(x <= eps for x in cert[key])
        assert all(x <= 2 * eps for x in cert["terminal_errors"])
        assert cert["entry"] <= eps
        assert cert["actual_excess"] == tab[v] - w.get(v, 0)
        assert cert["actual_excess"] <= cert["bound"] <= (5 * r - 2) * eps
        assert all(len(t) <= r + 1 for t in cert["aux_scopes"])
        out += min(tab[v], cert["bound"])
    assert tv(tab, w) <= out <= len(tab) * (5 * r - 2) * eps


def exact():
    n = 5
    words = list(product((0, 1), repeat=n))
    n_exact = 0
    for a, b in combinations(words, 2):
        h = {a: F(2, 7), b: F(5, 7)}
        oracle = lambda s: project(h, tuple(range(n)), s)
        w, run = assemble(n, 2, 0, oracle)
        assert w == h and len(run.leaves) == 2
        assert len(run.cache) - 1 <= n * (2 * len(run.leaves) - 1) + 1
        test_cert(run, tuple(range(n)), h, 0)
        n_exact += 1
    w, run = assemble(0, 1, 0, lambda s: {(): 1})
    assert w == {(): 1}
    h = {(i, 0): F(1, 9) for i in range(9)}
    oracle = lambda s: project(h, (0, 1), s)
    w, run = assemble(2, 9, 0, oracle)
    assert w == h and len(run.anchor) == 1
    assert max(len(t.path) for t in run.leaves) == 8
    assert split_values({0: 1, 1: 1, 2: 1}, 1) is None
    assert split_values({0: 1, 1: 1, 2: 1, 3: 1}, 1) is not None
    return n_exact


def noisy():
    rng = random.Random(20261220)
    tests, tables, extras, general = 0, 0, 0, 0
    for q in range(2, 8):
        n = q + 2
        full = tuple(range(n))
        for case in range(7):
            points = list(dict.fromkeys(tuple(rng.randrange(3) for _ in full)
                                        for _ in range(2*q)))[:q]
            assert len(points) == q
            weights = [rng.randrange(1, 500) for _ in points]
            if case % 3 == 0:
                weights[-1] = 1
            h = dict(zip(points, (F(p, sum(weights)) for p in weights)))
            eta = F(1, 5000 + 2 * q) if case % 2 else F(1, 180 + q)
            def make(s):
                a = project(h, full, s)
                x = rng.choice(list(a))
                if (len(a) < q or case % 2):
                    y = tuple(rng.randrange(3) for _ in s)
                else:
                    y = rng.choice(list(a))
                f = a[x] if len(a) == q and y not in a else min(eta, a[x])
                if f <= eta:
                    a[x] -= f
                    a[y] = a.get(y, 0) + f
                return {v: z for v, z in a.items() if z}
            tabs = {s: make(s) for k in range(1, min(q+1,n)+1)
                    for s in combinations(full, k)}
            tables += len(tabs)
            tabs[full] = make(full)
            assert len(tabs[full]) <= q
            eps = 2 * eta
            assert defect(n, q, tabs) <= eps
            assert all(tv(tabs[s], project(h, full, s)) <= eta for s in tabs)
            w, run = assemble(n, q, eps, tabs.__getitem__)
            assert len(run.cache) - 1 <= (2 * len(run.leaves) - 1) * n + 1
            assert all(len(t) <= len(run.leaves) + 1 for t in run.cache)
            for s, tab in tabs.items():
                assert tv(tab, project(w, full, s)) <= q*(5*q-2)*eps
            for s in rng.sample(list(tabs), 5) + [full]:
                test_cert(run, s, tabs[s], eps)
                general += 1
            assert max(len(s) for s in run.cache) == n
            tests += 1
            extras += 1
    return tests, tables, extras, general


def lower():
    # Restrict the uniform single-flip law at small mass a per word, then
    # retain only the first q-1 single flips. For nested scopes up to q+1
    # the positive variation is exactly a times the count of missing flips.
    rng = random.Random(618116)
    trials, hypergeom = 0, 0
    for q in range(2, 19):
        s = q + 1
        n = 2 * s
        a = F(1, n * 20)
        eps = 2*a
        def tab(S):
            h = (0,) * len(S)
            m = min(q-1, len(S))
            out = {h: 1-m*a}
            for i in range(m):
                out[h[:i] + (1,) + h[i+1:]] = a
            return out
        sup = max(F(j * comb(n-j, s-1), comb(n,s)) for j in range(1,n+1)
                  if n-j >= s-1)
        assert sup == F(s, 2*s-1)
        assert (q*sup).numerator//(q*sup).denominator == q//2
        hypergeom += 1
        for _ in range(23):
            S = tuple(sorted(rng.sample(range(n), s)))
            T = S[:q-1]
            T = T[2:] + S[-2:]
            assert tv(tab(T), project(tab(S), S, T)) == min(2, q-1)*a
        _, run = assemble(n, q, eps, tab)
        assert len(run.leaves) == 1 and run.answer == {(0,)*n: 1}
        test_cert(run, tuple(range(s)), tab(tuple(range(s))), eps)
        # For modest n, directly pick a guaranteed projection for each
        # generated q-sparse alternative. Higher q uses the checked formula.
        if q <= 7:
            all_s = list(combinations(range(n), s))
            for _ in range(7):
                h = {tuple(rng.randrange(2) for _ in range(n)): F(1, q)
                     for _ in range(q)}
                assert len(h) == q
                S = min(all_s, key=lambda S: sum(sum(v[i] for i in S) == 1 for v in h))
                got = tv(tab(S), project(h, tuple(range(n)), S))
                assert got >= (q - 1 - q//2) * a
                trials += 1
    # Exponentially many coordinates give the stronger all-q-1-lost bound.
    for q in range(2, 8):
        s, n = q + 1, q * 2**q + 1
        a = F(1, n)
        pool = list(product((0, 1), repeat=q))
        columns = [rng.choice(pool) for _ in range(n)]
        groups = defaultdict(list)
        for i, c in enumerate(columns):
            groups[c].append(i)
        S = tuple(next(g[:s] for g in groups.values() if len(g) >= s))
        h = {tuple(c[j] for c in columns): F(1, q) for j in range(q)}
        assert len(h) == q
        w = project(h, tuple(range(n)), S)
        assert set(w) <= {(0,)*s, (1,)*s}
        t = {(0,)*s: 1-(q-1)*a}
        t.update({(0,)*i+(1,)+(0,)*(q-i): a for i in range(q-1)})
        assert tv(t, w) >= (q-1)*a
        trials += 1
    return hypergeom, trials


if __name__ == "__main__":
    e = exact()
    no = noisy()
    lo = lower()
    print("A116 PASS: exact pairs=%d; noisy cases=%d, short tables=%d,"
          " extra tables=%d, routed scopes=%d; lower formulas=%d,"
          " explicit lower controls=%d" % ((e,) + no + lo))

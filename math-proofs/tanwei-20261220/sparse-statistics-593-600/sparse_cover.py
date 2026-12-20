"""A117: bounded-coordinate witnesses for TV of two sparse product laws.

No third-party dependencies. Rows are tuples of comparable or incomparable
hashable symbols; coordinates are tuple indices. Probability masses should
be exact (e.g. Fraction). Distinct support words and the signs after
cancelling common mass are used to build short, nonadaptive scope lists.
"""
from collections import defaultdict
from dataclasses import dataclass


def projection(word, scope):
    return tuple(word[j] for j in scope)


def marginal(law, scope):
    out = defaultdict(int)
    for row, mass in law.items():
        out[projection(row, scope)] += mass
    return dict(out)


def tv(a, b):
    return sum(max(0, mass - b.get(row, 0)) for row, mass in a.items())


def anchor(words):
    """Greedy separating coordinate set, at most len(words)-1 coordinates."""
    if len(words) <= 1:
        return ()
    scopes = []
    while True:
        groups = {}
        for row in words:
            val = projection(row, scopes)
            if val in groups:
                other = groups[val]
                coord = next((j for j in range(len(row)) if row[j] != other[j]), None)
                if coord is None:
                    raise ValueError("duplicate target word")
                scopes.append(coord)
                break
            groups[val] = row
        else:
            return tuple(sorted(scopes))


@dataclass(frozen=True)
class Test:
    scope: tuple
    targets: tuple
    event: frozenset


def _make_test(scope, indices, targets, enemies):
    s = tuple(sorted(scope))
    rows = frozenset(projection(targets[i], s) for i in indices)
    assert all(projection(w, s) not in rows for w in enemies)
    return Test(s, tuple(targets[i] for i in indices), rows)


def _batch(indices, target, enemy, k):
    if not indices:
        return []
    a = anchor([target[i] for i in indices])
    cap = k - len(a)
    a_reverse = {projection(target[i], a): i for i in indices}
    slots = {i: [] for i in indices}
    for w in enemy:
        i = a_reverse.get(projection(w, a))
        if i is not None:
            j = next(j for j in range(len(w)) if w[j] != target[i][j])
            slots[i].append(j)

    # The cost counts opposing words, even when multiple coordinates agree.
    # Keeping duplicate coordinates can only overcharge the plan.
    oversized = [i for i in indices if len(slots[i]) > cap]
    assert len(oversized) <= 1
    if oversized:
        i = oversized[0]
        flags = {next(j for j in range(len(w)) if w[j] != target[i][j])
                 for w in enemy}
        tests = [_make_test(flags, (i,), target, enemy)]
        stay = tuple(h for h in indices if h != i)
        if stay:
            extra = {j for h in stay for j in slots[h]}
            assert len(extra) <= cap
            tests.append(_make_test(set(a) | extra, stay, target, enemy))
        return tests

    order = sorted(indices, key=lambda i: len(slots[i]), reverse=True)
    packs = []
    for i in order:
        size = len(slots[i])
        for j, (old, group) in enumerate(packs):
            if old + size <= cap:
                packs[j] = (old + size, group + [i])
                break
        else:
            packs.append((size, [i]))
    return [_make_test(set(a) | {j for i in group for j in slots[i]},
                       tuple(group), target, enemy)
            for _, group in packs]


def universal_count(n, p, k):
    """Number of tests guaranteed if n target, p opposing words, k>=p."""
    if p < 1 or n < 1 or k < p:
        raise ValueError("require both supports nonempty and scope budget >= p")
    options = []
    for h, b in ((1, p), (2, (2*p+2)//3), (3, (p+1)//2)):
        g = k - b + 1
        options.append((h * ((n+g-1)//g), h, g))
    return min(options, key=lambda x: (x[0], -x[2], x[1]))


def cover(target_words, opposing_words, k):
    """Return a disjoint assignment of target words to pure small events.

    Event for every Test avoids every opposing word. Other target words
    may also belong to that event. Scope budget k>=number of opponents.
    Test scopes can coincide; no claim of optimality for this construction.
    """
    targets, enemies = tuple(target_words), tuple(opposing_words)
    if (not targets or not enemies or len(set(targets)) != len(targets)
        or len(set(enemies)) != len(enemies) or set(targets).intersection(enemies)
        or len({len(w) for w in targets+enemies}) != 1):
        raise ValueError("require nonempty disjoint sets of equal-length words")
    cap, pack_cap, g = universal_count(len(targets), len(enemies), k)
    tests = []
    for start in range(0, len(targets), g):
        result = _batch(tuple(range(start, min(start+g, len(targets)))),
                        targets, enemies, k)
        assert len(result) <= pack_cap
        tests.extend(result)
    assert len(tests) <= cap
    assert all(len(t.scope) <= k for t in tests)
    assert {x for t in tests for x in t.targets} == set(targets)
    assert sum(len(t.targets) for t in tests) == len(targets)
    return tuple(tests)


def certificates(a, b, k=None):
    """Compare pre-given sparse probability laws, not reconstruct unknown support.

    Return all feasible one-sided plans, with projected TVs and pure-event
    differences. Reading those marginal TVs gives a global upper certificate.
    If a plan is unavailable because k is small, no universal cover is claimed.
    """
    for law in (a,b):
        if (not law or any(p < 0 for p in law.values()) or sum(law.values()) != 1
            or len({len(w) for w in law}) != 1):
            raise ValueError("normalized nonnegative tuple law required")
    if len(next(iter(a))) != len(next(iter(b))):
        raise ValueError("same coordinate space required")
    if k is None:
        k = max(sum(p > 0 for p in law.values()) for law in (a,b)) + 1
    pos = {w: p-b.get(w, 0) for w,p in a.items() if p > b.get(w,0)}
    neg = {w: p-a.get(w, 0) for w,p in b.items() if p > a.get(w,0)}
    out = {"global_tv": sum(pos.values()), "plans": []}
    if not pos:
        out.update(upper=0, peak=0)
        return out
    for side, opp, mu, nu in ((pos,neg,a,b), (neg,pos,b,a)):
        if k < len(opp):
            continue
        # The witness theorem is unweighted; sorting by masses helps the
        # observed largest witness, without changing its theoretical guarantee.
        targets = sorted(side, key=side.get, reverse=True)
        tests = cover(targets, opp, k)
        measures = []
        for t in tests:
            u, v = marginal(mu, t.scope), marginal(nu, t.scope)
            diff = sum(u.get(w, 0) - v.get(w, 0) for w in t.event)
            vt = tv(u,v)
            assert sum(side[w] for w in t.targets) <= diff <= vt
            measures.append((t, diff, vt))
        assert out["global_tv"] <= sum(x[1] for x in measures)
        out["plans"].append(tuple(measures))
    if out["plans"]:
        out["upper"] = min(sum(x[1] for x in plan) for plan in out["plans"])
        out["peak"] = max(x[2] for plan in out["plans"] for x in plan)
    return out


def two_star(q):
    """Explicit disjoint two-star laws proving asymptotic factor at least 2."""
    from fractions import Fraction
    if q < 2:
        raise ValueError("q>=2")
    t = q-1
    zero, one = (0,)*(2*t)+(0,), (0,)*(2*t)+(1,)
    a, b = {zero: Fraction(1,2)}, {one: Fraction(1,2)}
    w = Fraction(1,2*t)
    for j in range(t):
        b[zero[:j] + (1,) + zero[j+1:]] = w
        i = t+j
        a[one[:i] + (1,) + one[i+1:]] = w
    return a,b


def two_star_visible(q, k):
    """Maximum two-star projected TV over every scope of size <= k."""
    from fractions import Fraction
    if q < 2 or k < 0:
        raise ValueError("q>=2 and k>=0")
    if k == 0:
        return Fraction(0)
    t = q-1
    return Fraction(max(min(k,t), min(k-1,2*t)), 2*t)

"""A116: polynomial robust gluing of sparse discrete marginal tables.

Coordinates are numbered 0,...,n-1. An oracle takes a sorted coordinate
tuple and returns {outcome_tuple: mass}; unlisted cells have mass zero.
Exact nonnegative probabilities (e.g. Fraction) are recommended. The
oracle promises cap-q, normalized tables and all nested TV defects <= eps
through level q+1. assemble() does not audit the whole oracle.
No third-party dependencies. See author manuscript #593.
"""
from collections import defaultdict
from dataclasses import dataclass
from itertools import combinations


def project(table, parent, child):
    idx = [parent.index(x) for x in child]
    out = defaultdict(int)
    for word, mass in table.items():
        out[tuple(word[i] for i in idx)] += mass
    return dict(out)


def tv(a, b):
    return sum(max(0, p - b.get(x, 0)) for x, p in a.items())


def defect(n, q, tables):
    """Optional exhaustive audit of every promised small nested comparison."""
    worst = 0
    for k in range(1, min(n, q + 1) + 1):
        for s in combinations(range(n), k):
            for d in range(1, k):
                for t in combinations(s, d):
                    worst = max(worst, tv(project(tables[s], s, t), tables[t]))
    return worst


def split_values(masses, eps):
    """Return one two-sided >eps split, or certify modal tail <=2 eps."""
    x = max(masses, key=masses.get)
    big = masses[x]
    total = sum(masses.values())
    if total - big <= 2 * eps:
        return None
    if big > eps:
        return frozenset((x,))
    part, count = [], 0
    for x, a in masses.items():
        part.append(x)
        count += a
        if count > eps:
            assert total - count > eps
            return frozenset(part)
    raise AssertionError("positive leaf was expected")


@dataclass
class Node:
    path: tuple
    z: object = None
    yes_values: object = None
    kids: tuple = ()
    word: tuple = ()
    mass: object = 0


class Router:
    def __init__(self, n, q, eps, oracle):
        if not (n >= 0 and q >= 1 and eps >= 0):
            raise ValueError("require n>=0, q>=1 and eps>=0")
        self.n, self.q, self.eps, self.oracle = n, q, eps, oracle
        self.cache = {(): {(): 1}}
        self.root = Node(())
        self.leaves = [self.root]
        self.answer = {}
        self.built = False

    def read(self, coords):
        s = tuple(sorted(set(coords)))
        if s not in self.cache:
            raw = self.oracle(s)
            if (any(len(v) != len(s) or p < 0 for v, p in raw.items())
                or sum(raw.values()) != 1):
                raise ValueError("invalid probability table at %r" % (s,))
            t = {v: p for v, p in raw.items() if p > 0}
            if len(s) <= self.q + 1 and len(t) > self.q:
                raise ValueError("support cap broken at %r" % (s,))
            self.cache[s] = t
        return s, self.cache[s]

    @staticmethod
    def coords(t):
        return tuple(z for z, vals, yes in t.path)

    @staticmethod
    def is_in(t, scope, word):
        return all((word[scope.index(z)] in vals) == yes
                   for z, vals, yes in t.path)

    def _condition_unnormalized(self, t, x):
        s, table = self.read(self.coords(t) + (x,))
        masses = defaultdict(int)
        for v, p in table.items():
            if self.is_in(t, s, v):
                masses[v[s.index(x)]] += p
        if not masses:
            raise ValueError("a protected leaf disappeared: bad defect promise")
        return masses

    def build(self):
        if self.built:
            return dict(self.answer)
        queue = [self.root]
        used = set()
        self.leaves = []
        n_leaves = 1
        while queue:
            t = queue.pop()
            modes = []
            for x in range(self.n):
                masses = self._condition_unnormalized(t, x)
                yes_values = split_values(masses, self.eps)
                if yes_values is not None:
                    if n_leaves == self.q:
                        raise ValueError("locally protected split would exceed the cap")
                    n_leaves += 1
                    t.z, t.yes_values = x, yes_values
                    used.add(x)
                    t.kids = tuple(Node(t.path + ((x, yes_values, side),))
                                   for side in (True, False))
                    queue.extend(reversed(t.kids))
                    break
                modes.append(max(masses, key=masses.get))
            else:
                t.word = tuple(modes)
                self.leaves.append(t)

        self.anchor, table = self.read(used)
        for v, p in table.items():
            t = self.root
            while t.kids:
                t = t.kids[0 if v[self.anchor.index(t.z)] in t.yes_values else 1]
            t.mass += p
        if any(t.mass <= 0 for t in self.leaves):
            raise ValueError("protected leaf absent from final anchor")
        self.answer = {t.word: t.mass for t in self.leaves}
        assert len(self.answer) == len(self.leaves)
        self.built = True
        return dict(self.answer)

    def _prob(self, t, scope, table, wanted, use):
        pos = [(scope.index(x), wanted[x]) for x in use]
        return sum(p for v, p in table.items()
                   if self.is_in(t, scope, v)
                   and all(v[i] == a for i, a in pos))

    def certify_atom(self, query_scope, word):
        """Certificate for mu_S(word)-W_S(word); S can be a larger extra.

        Input query_scope is sorted. The oracle must also provide its table.
        Apart from S itself, only scopes of size <=len(leaves)+1 are read.
        Returned errors are directly measured positive parts, not assumptions
        that every nested comparison on the entire oracle was audited.
        """
        self.build()
        ss = tuple(sorted(set(query_scope)))
        if len(ss) != len(word) or tuple(query_scope) != ss:
            raise ValueError("query scope must be sorted, without repetition")
        wanted = dict(zip(ss, word))
        scopes, prob = set(), {}

        def row(t, use):
            a, asp = self.read(self.coords(t) + tuple(use))
            scopes.add(a)
            return a, asp, self._prob(t, a, asp, wanted, use)

        def walk(t):
            if not t.kids:
                diff = next((x for x in ss if wanted[x] != t.word[x]), None)
                b = set() if diff is None else {diff}
                _, _, p = row(t, b)
                target = t.mass if diff is None else 0
                err = max(0, p - target)
                prob[id(t)] = p
                return b, target, err, [], [], [err]

            cs = [walk(u) for u in t.kids]
            b = set.union(*(c[0] for c in cs))
            target = sum(c[1] for c in cs)
            _, _, p = row(t, b)
            joint, table = self.read(self.coords(t) + tuple(b) + (t.z,))
            scopes.add(joint)
            lift = max(0, p - self._prob(t, joint, table, wanted, b))
            drops = [max(0, self._prob(u, joint, table, wanted, b) - prob[id(u)])
                     for u in t.kids]
            prob[id(t)] = p
            return (b, target, lift + sum(drops) + sum(c[2] for c in cs),
                    [lift] + cs[0][3] + cs[1][3],
                    drops + cs[0][4] + cs[1][4], cs[0][5] + cs[1][5])

        b, target, bound, lifts, drops, terminals = walk(self.root)
        _, table = self.read(ss)
        p = table.get(tuple(word), 0)
        enter = max(0, p - prob[id(self.root)])
        assert p - target <= enter + bound
        return {
            "actual_excess": p - target, "bound": enter + bound,
            "root_witnesses": tuple(sorted(b)), "entry": enter,
            "lift_errors": tuple(lifts), "drop_errors": tuple(drops),
            "terminal_errors": tuple(terminals), "aux_scopes": tuple(sorted(scopes)),
        }


def assemble(n, q, eps, oracle):
    run = Router(n, q, eps, oracle)
    answer = run.build()
    return answer, run

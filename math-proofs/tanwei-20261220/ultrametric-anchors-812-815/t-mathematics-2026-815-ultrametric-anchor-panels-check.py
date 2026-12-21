#!/usr/bin/env python3
"""Author cold replay: python t-mathematics-2026-815-ultrametric-anchor-panels-check.py"""
from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path
from random import Random
from runpy import run_path

T = run_path(str(Path(__file__).with_name("t-tool-2026-ultrametric-anchor-panels.py")))
design, adequate, gadget = [T[k] for k in ("design", "adequate", "three_matching_gadget")]
rng = Random(815338)


def bits(E):
    E = tuple(E)
    for m in range(1 << len(E)):
        yield tuple(e for i, e in enumerate(E) if m >> i & 1)


def exact_panel(n, k, panel, a, h, tau, delta):
    """Independent minimax-closure oracle; does not use the phase conditions."""
    N = n+k
    pairs = tuple(combinations(range(N),2))
    D = {e: (a if e[1] < n else h) for e in pairs}
    cap = h+tau+delta+1

    def close(pin=None):
        U = [[0 if i == j else cap for j in range(N)] for i in range(N)]
        for i,j in panel:
            U[i][j] = U[j][i] = D[i,j]+tau
        if pin:
            (i,j), t = pin
            U[i][j] = U[j][i] = min(U[i][j],t)
        for z in range(N):
            for i in range(N):
                for j in range(N):
                    U[i][j] = min(U[i][j],max(U[i][z],U[z][j]))
        return U

    U = close()
    lo = {e: D[e]-tau for e in panel}
    for i,j in pairs:
        d = D[i,j]
        if U[i][j] > d+delta:
            return False
        if d > delta:
            top = d-delta
            floor = max([0]+[b for b in lo.values() if 0 < b < top])
            V = close(((i,j),(top+floor)/2))
            if all(V[x][y] >= b for (x,y),b in lo.items()):
                return False
    return True


windows = [
    (1,3,Q(1,4),Q(5,2)),   # interaction
    (1,3,Q(1,4),Q(9,4)),   # exact crossing threshold
    (1,3,Q(1,4),2),        # separated
    (1,3,Q(1,4),1),        # a==delta
    (1,3,Q(1,4),Q(1,4)),   # a>delta, equal tolerances
    (1,3,1,1),             # exact tight threshold, separated
    (1,3,1,Q(1,2)+1),      # one phase still forced external lower
    (2,3,Q(1,2),Q(3,2)),  # exact tight and crossing thresholds, a>delta
    (2,3,Q(1,2),2),        # exact tight threshold, external lower alone
    (1,3,1,3),             # h==delta, separated
    (1,3,1,4),             # h<delta and crossing available
    (1,3,0,0),             # exact answer requested
]
pchecks = 0
for n,k in [(2,1),(2,2),(2,3),(3,2)]:
    for p in bits(combinations(range(n+k),2)):
        for a,h,t,d in windows:
            # use all rational operands in this oracle
            W = tuple(map(Q,(a,h,t,d)))
            assert adequate(n,k,p,*W) == exact_panel(n,k,p,*W), (n,k,p,W)
            pchecks += 1

optchecks = 0
for it in range(200):
    n,k = rng.choice([(2,1),(2,2),(2,3),(3,1),(3,2),(4,1)])
    W = rng.choice(windows)
    E = {e:Q(rng.randrange(0,10),rng.randrange(1,4))
         for e in combinations(range(n+k),2) if rng.randrange(5)}
    p = design(n,k,E,*W)
    best = min((sum((E[e] for e in S),Q(0)) for S in bits(E)
                if adequate(n,k,S,*W)),default=None)
    assert (None if p is None else p[0]) == best
    if p is not None:
        assert exact_panel(n,k,p[1],*tuple(map(Q,W)))
    optchecks += 1

core = (1,3,"1/4","5/2")
mchecks = 0
for it in range(300):
    n,k = rng.randint(2,7),rng.randint(1,2)
    E = {e:Q(rng.randrange(0,20),rng.randrange(1,4))
         for e in combinations(range(n+k),2) if rng.randrange(4)}
    p = design(n,k,E,*core,solver="intersection")
    s = design(n,k,E,*core,solver="partition")
    assert (None if p is None else p[0]) == (None if s is None else s[0])
    if p is not None:
        assert adequate(n,k,p[1],*core)
    mchecks += 1

uchecks = 0
for it in range(120):
    n,k = rng.randint(2,7),rng.randint(1,4)
    E = {e:1 for e in combinations(range(n+k),2)
         if e[0] >= n or rng.randrange(3)}
    a,b = design(n,k,E,*core),design(n,k,E,*core,solver="partition")
    assert (None if a is None else a[0]) == (None if b is None else b[0])
    uchecks += 1

joint = {(0,1):3,(2,3):1,**{e:2 for e in product(range(2),range(2,4))}}
J = design(2,2,joint,*core)
assert J[0] == 8 and (0,1) in J[1]
# Separate spoke trees cost 4 each, total with mandatory clique edge is 9.
assert sum(joint[e] for e in joint if e != (0,1)) == 9
split = {e:(5 if e==(0,1) else 1) for e in joint}
assert design(2,2,split,*core)[0] == 5
assert design(2,2,split,1,3,"1/4",2)[0] == 8


def matching(q, ts):
    for S in combinations(ts,q):
        if all(len({t[j] for t in S}) == q for j in range(3)):
            return S
    return None


def rainbow_partition(n, E, c):
    H = {e for e in E if e[1] < n}
    options = [[] for _ in range(n)]
    for s in combinations(range(n),3):
        es = tuple(e for e in combinations(s,2) if e in H)
        if len(es) >= 2 and len({c[x] for x in s}) == 3:
            m = sum(1 << x for x in s)
            for x in s:
                options[x].append((m,es[:2]))

    def search(mask):
        if not mask:
            return ()
        x = (mask & -mask).bit_length()-1
        for t,es in options[x]:
            if t & mask == t:
                p = search(mask^t)
                if p is not None:
                    return es+p
        return None

    return search((1 << n)-1)


hchecks = 0
yes = 0
for q in (1,2):
    for ts in bits(product(range(q), repeat=3)):
        n,k,E,c,b = gadget(q,ts)
        M = matching(q,ts)
        Y = rainbow_partition(n,E,c)
        assert (M is None) == (Y is None)
        if Y is not None:
            panel = set(Y) | {e for e in E if e[1] >= n}
            assert sum(E[e] for e in panel) == b
            assert adequate(n,k,panel,*core)
            yes += 1
        if q == 1:
            p = design(n,k,E,*core)
            assert (p is not None and p[0] <= b) == (M is not None)
        hchecks += 1

print(f"PASS {pchecks} closure checks, {optchecks} menu optima, "
      f"{mchecks} intersection-vs-DP, {uchecks} unit-vs-DP, "
      f"{hchecks} reduction round trips ({yes} YES), 3 strict controls")

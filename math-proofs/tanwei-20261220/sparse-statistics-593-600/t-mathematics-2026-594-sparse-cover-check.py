"""Author replay #594/A117; companion file sparse_cover.py."""
from fractions import Fraction as F
from itertools import combinations, product
from random import Random

from sparse_cover import (_batch, certificates, cover, marginal, two_star,
                          two_star_visible, tv, universal_count)


def normalized(rows, offset=0):
    w = [i*i+1+offset for i in range(1,len(rows)+1)]
    return dict(zip(rows, (F(a,sum(w)) for a in w)))


def verify(a,b,k,q=None):
    out = certificates(a,b,k)
    assert out["global_tv"] == tv(a,b)
    for plan in out["plans"]:
        assert all(len(test.scope) <= k and 0 <= diff <= d
                   for test,diff,d in plan)
        assert out["global_tv"] <= sum(diff for test,diff,d in plan)
        if q is not None:
            assert len(plan) <= 6
            assert q+1 == k
    if out["plans"]:
        assert out["upper"] >= out["global_tv"]
        assert out["peak"] * min(map(len, out["plans"])) >= out["global_tv"]
    return bool(out["plans"])


def exhaustive():
    words = tuple(product((0,1), repeat=3))
    calls = 0
    for signs in product((-1,0,1), repeat=len(words)):
        rows = [tuple(x for x,s in zip(words,signs) if s==side) for side in (1,-1)]
        if not (1 <= len(rows[0]) <= 4 and 1 <= len(rows[1]) <= 4):
            continue
        if not verify(normalized(rows[0]),normalized(rows[1],2),4+1,4):
            raise AssertionError("missing plan")
        calls += 1
    return calls


def integer_partitions(n, cap=None):
    if not n:
        yield ()
        return
    for j in range(min(n,cap if cap is not None else n),0,-1):
        for r in integer_partitions(n-j,j):
            yield (j,)+r


def make_slots(counts, cap):
    p, g = sum(counts), len(counts)
    target = []
    for i in range(g):
        row = tuple(int(i==j+1) for j in range(g-1))+(0,)*p
        target.append(row)
    enemy = []
    j = g-1
    for i, c in enumerate(counts):
        for _ in range(c):
            row = target[i]
            enemy.append(row[:j]+(1,)+row[j+1:])
            j += 1
    k = g-1+cap
    return tuple(target),tuple(enemy),k


def pack_controls():
    # All parts are separate real opponents with different discrepancy
    # columns. The unit-pattern prefix forces the full anchor width g-1.
    tests = seen2 = seen3 = 0
    for p in range(2,24):
        for counts in integer_partitions(p):
            for h, cap in ((1,p),(2,(2*p+2)//3),(3,(p+1)//2)):
                needs = max(0,p-cap-len(counts)+1)
                c = counts+(0,)*needs
                target,enemy,k = make_slots(c,cap)
                assert k >= p
                packs = _batch(tuple(range(len(target))),target,enemy,k)
                assert len(packs)<=h
                assert all(len(t.scope)<=k for t in packs)
                tests += 1
                seen2 += len(packs)==2 and max(c)>cap
                seen3 += len(packs)==3
    assert seen2 and seen3
    return tests, seen2, seen3


def random_checks():
    rng = Random(20261220)
    ntest = 0
    for q in (2,3,4,5,8,11,24,41,100):
        for case in range(25):
            d = 5+q
            base = [(rng.randrange(3),) +
                    tuple(rng.choice((0,0,0,1,2)) for _ in range(d-1))
                    for _ in range(2*q)]
            base = list(dict.fromkeys(base))
            a = normalized(base[:q])
            b = normalized(base[-q:],case)
            assert verify(a,b,q+1,q) or tv(a,b)==0
            for k in (len(a),len(b)+2, len(a)+len(b)-1):
                verify(a,b,k)
            ntest += 1
    a={(0,0):F(1,2),(1,1):F(1,2)}
    assert certificates(a,a)["upper"]==0
    assert universal_count(100,100,101)[0]<=6
    return ntest


def stars_and_noise():
    scopes = 0
    for q in range(2,8):
        a,b = two_star(q)
        m = 2*q-1
        assert tv(a,b)==1
        for k in range(m+1):
            best = 0
            for s in combinations(range(m),k):
                best = max(best,tv(marginal(a,s),marginal(b,s)))
                scopes += 1
            assert best==two_star_visible(q,k)
        assert two_star_visible(q,q+1)==F(q,2*q-2)
    # Exact local noise lower certificate for some larger budgets, without
    # enumerating 2^(2q-3) scopes. The added common mass cancels.
    noise = 0
    for q in range(4,38):
        t = F(1,100+q)
        m = 2*q-3
        a,b=two_star(q-1)
        a={w:t*x for w,x in a.items()}
        b={w:t*x for w,x in b.items()}
        a[(2,)*m]=b[(2,)*m]=1-t
        assert len(a)==len(b)==q and tv(a,b)==t
        visible = two_star_visible(q-1,q+1)
        assert 1/visible==F(2*(q-2),q)
        chosen = tuple(range(q))+(m-1,)
        assert tv(marginal(a,chosen),marginal(b,chosen))==t*visible
        noise += 1
    return scopes,noise


if __name__=="__main__":
    e=exhaustive()
    packs=pack_controls()
    rand=random_checks()
    stars=stars_and_noise()
    print("A117 PASS: ternary sign assignments=%d, integer pack controls=%d,"
          " oversized controls=%d, three packs=%d, randomized pairs=%d,"
          " two-star scopes=%d, observation-noise controls=%d" % ((e,)+packs+(rand,)+stars))

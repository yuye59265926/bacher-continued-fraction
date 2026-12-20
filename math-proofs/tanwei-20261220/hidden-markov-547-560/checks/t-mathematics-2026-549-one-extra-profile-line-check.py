"""Author replay #549; requires one_extra_profile_line.py plus local_support_reversible.py."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from one_extra_profile_line import audit, demo, rank
from local_support_reversible import compile_local, positive_anchors, normalize_columns


def family(m,arcs):
    raw=[]
    for a in range(m):
        S={a}|{b for i,b in arcs if i==a}
        u=tuple(Q(1,2) if j in S else Q(1) for j in range(m))
        raw.append([(1/sum(u),u)]+[(Q(1,2),tuple(Q(i==j) for i in range(m)))
                                  for j in sorted(S)])
    M=compile_local([normalize_columns(R) for R in raw])
    D=compile_local([normalize_columns(positive_anchors(R)) for R in raw],
                    expected=M["triples"])
    assert M["grouped_states"]==3*m and rank(M["P"])==3*m
    assert all(x>0 for row in D["P"] for x in row)
    assert all(x>0 for T in M["triples"] for row in T for x in row)
    assert D["grouped_states"]==2*m+len(arcs) and rank(D["P"])==3*m
    return M,D


def cycle(m):
    return {(i,(i+1)%m) for i in range(m)}


def referee(M):
    return audit(M["P"],M["pi"],M["emissions"])


def lumped_words(M,key):
    P,pi,E=M["P"],M["pi"],M["emissions"]
    tag=tuple(key(e) for e in E)
    @lru_cache(None)
    def propagate(w):
        if not w:
            return pi
        v=propagate(w[:-1])
        return tuple(sum(v[i]*P[i][j] for i,a in enumerate(tag) if a==w[-1])
                     for j in range(len(v)))
    return lambda w:sum(propagate(w))


def main():
    V=demo()
    assert V["excludes_through"]==4 and len(V["obstructions"])==3
    C=cycle(4)
    M,_=family(4,C)
    assert referee(M)["excludes_through"] is None
    # Tight no-exclusion control: one extra state really suffices.
    M,D=family(4,C|{(0,2)})
    R=referee(M)
    assert R["excludes_through"]==12 and D["grouped_states"]==13
    key=lambda r:"L" if not (r[2] or r[3]) else (2 if r[2] else 3)
    p,q=lumped_words(M,key),lumped_words(D,key)
    for k in range(6):
        for w in product(("L",2,3),repeat=k):
            assert p(w)==q(w)
    assert any(len(L)==3 for L in R["surviving_lines"])
    # Two distinct indegree-two profiles force two extra states: exact minima.
    cases=[(4,C|{(0,2),(1,3)},14),
           (6,cycle(6)|{(0,2),(1,4)},20)]
    for m,arcs,exact in cases:
        M,D=family(m,arcs)
        R=referee(M)
        assert R["excludes_through"]==3*m+1==exact-1
        assert R["surviving_lines"]==() and D["grouped_states"]==exact
        assert all(z is not None for _,z in R["obstructions"])
        print("PASS exact positive minimum:", m,exact,"rejected lines:",len(R["obstructions"]))
    # More extra arcs: exclude one extra, without claiming the full gap.
    M,D=family(5,{(i,(i+k)%5) for i in range(5) for k in (1,2)})
    assert referee(M)["excludes_through"]==16 and D["grouped_states"]==20
    # Noncollinear is not the same as merely unequal: two nested supports lie
    # with a deterministic profile on a line, and the certificate stays silent.
    M,D=family(5,cycle(5)|{(0,2),(0,3),(1,3)})
    R=referee(M)
    assert R["excludes_through"]==15
    assert any(sum(max(R["profiles"][i])==1 for i in I)==1 and len(I)==3
               for I in R["surviving_lines"])
    # A nonminimal invertible duplicate model is not a legitimate reference.
    try:
        audit(((Q(3,4),Q(1,4)),(Q(1,4),Q(3,4))),(Q(1,2),)*2,((1,0),(1,0)))
    except ValueError as e:
        assert str(e)=="reference is not linearly minimal"
    else:
        raise AssertionError("nonminimal reference passed")
    print("PASS 1 tight positive control, 364 quotient words, 2 inconclusive controls, and demo")


if __name__=="__main__":
    main()

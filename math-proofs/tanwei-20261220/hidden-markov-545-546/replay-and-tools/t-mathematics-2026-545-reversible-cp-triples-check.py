"""Author exact rational replay for #545. Put A68 in the same folder
as reversible_triples.py. Python standard library only."""
from contextlib import redirect_stdout
from fractions import Fraction as Q
from itertools import product
from io import StringIO
import json
import sys
from unittest.mock import patch

from reversible_triples import _pd, compile_model, example, main, strictify, triangle_free_obstruction, packing_rank_lower

edges=[(i,(i+1)%5) for i in range(5)]


def exampleD(a,b,c):
    return [[a if i==j else b if (i-j)%5 in (1,4) else c for j in range(5)] for i in range(5)]


def pk(out,w):
    if not w:
        return Q(1)
    pi,lab,P=(out[k] for k in ("pi","labels","P"))
    v=[p if b==w[0] else Q(0) for p,b in zip(pi,lab)]
    for a in w[1:]:
        v=[sum(x*z for x,z in zip(row,v) if z) if b==a else Q(0)
           for row,b in zip(zip(*P),lab)]
    return sum(v)


def pair_chain(out,w):
    if not w:
        return Q(1)
    D,p=out["triples"],out["pairs"]
    if len(w)==1:
        return sum(p[w[0]])
    cur=p[w[0]][w[1]]
    for i,a,b in zip(w,w[1:],w[2:]):
        cur=cur*D[a][i][b]/p[i][a] if p[i][a] else Q(0)
    return cur


def verify_compiler():
    mixed=[]
    for a in range(3):
        u=[Q(2 if i==a else 1) for i in range(3)]
        v=[Q(1,2) if i==a else Q(-1,2) if i==(a+1)%3 else Q(0) for i in range(3)]
        mixed.append([[x+s*y for x,y in zip(u,v)] for s in (-1,1)])
    cases=[(example(),True),(example(False),False),(mixed,True),
           ([[(1,0)],[(0,1)]],False)]
    n=balances=0
    for factors,positive in cases:
        obj=compile_model(factors)
        P,pi,lab=(obj[a] for a in ("P","pi","labels"))
        assert sum(pi)==1 and min(pi)>0 and obj["positive_hidden"]==positive
        for i,j in product(range(len(pi)),repeat=2):
            assert sum(P[i])==1 and pi[i]*P[i][j]==pi[j]*P[j][i]
            balances+=1
        for k in range(1,5):
            for w in product(range(len(factors)),repeat=k):
                ph=pk(obj,w)
                assert ph==pair_chain(obj,w)==pk(obj,w[::-1])
                n+=1
    try:
        compile_model([[(1,1)],[(1,2)]])
    except ValueError:
        pass
    else:
        raise AssertionError("accepted unbalanced pair marginals")
    return n,balances


def three_zones():
    strict=exampleD(8,7,7)
    boundary=exampleD(6,4,1)
    outside=exampleD(Q(1),Q(3,5),Q(1,20))
    expected=[(5,"no obstruction certified"),
              (0,"no strictly positive reversible transition"),
              (Q(-1,2),"no reversible representation")]
    # The strict matrix has pairing 5*(8-14+14)=40, not simply the degree.
    expected[0]=(40,"no obstruction certified")
    for D,(q,v) in zip((strict,boundary,outside),expected):
        case=triangle_free_obstruction(D,edges)
        assert case["pairing"]==q and case["verdict"]==v and case["positive_definite"]
        K=[[Q(a)/sum(row) for a in row] for row in D]
        block=[[K[i][b]*K[a][c]/25 for b,c in product(range(5),repeat=2)]
               for i,a in product(range(5),repeat=2)]
        assert _pd(block)   # denominator and framing from interleaving, rank=25
        # Explicit hidden pair realization has this pair stationarity
        def probs(w):
            if len(w)==1:
                return Q(1,5)
            G=Q(1,25)
            for i,j in zip(w,w[2:]):
                G*=K[i][j]
            return G
        for w in product(range(5),repeat=5):
            assert probs(w)==probs(w[::-1])
        if v=="no reversible representation":
            assert min(map(min,K))>0
    return 3,3*5**5


def rank_gap():
    E=[(i,j) for i in (0,1) for j in (2,3,4)]
    V=[tuple(Q(i in e) for i in range(5)) for e in E]
    # D0 diagonal is 8-degree: add 8-2*degree squared mass after edge factors.
    for i in range(5):
        d=sum(i in e for e in E)
        V += [tuple(Q(j==i) for j in range(5))]*(8-2*d)
    V.append(tuple(Q(1,100) for i in range(5)))
    D=[[sum(v[i]*v[j] for v in V) for j in range(5)] for i in range(5)]
    assert all(sum(row)==8+Q(1,2000) for row in D) and _pd(D)
    certificate=packing_rank_lower(D,E,5)
    assert certificate["certified"] and certificate["low"]==Q(1,10000)
    assert certificate["threshold"]>Q(1,175)
    W=strictify(V)
    assert all(min(v)>0 for v in W)
    assert all(D[i][j]==sum(v[i]*v[j] for v in W) for i,j in product(range(5),repeat=2))
    obj=compile_model([V]*5)
    assert obj["pairs"]==tuple(tuple(Q(1,25) for i in range(5)) for j in range(5))
    # There is a 25-state ordinary (possibly nonreversible) pair realization;
    # every deterministic-readout reversible one needs at least 30.
    return certificate["low"],certificate["threshold"]


def rotations_and_cli():
    V=[(1,1,1),(1,0,0),(0,1,1)]
    W=strictify(V)
    assert min(map(min,W))>0
    for i,j in product(range(3),repeat=2):
        assert sum(v[i]*v[j] for v in V)==sum(v[i]*v[j] for v in W)
    balanced=[V,V,V] # Its raw row sums are not symmetric; test the raw Gram only.
    assert len(W)==3
    try:
        strictify(example(False)[0])
    except ValueError:
        pass
    else:
        raise AssertionError("expected no anchor in boundary factors")
    argv=sys.argv
    try:
        sys.argv=["reversible_triples.py","obstruct","D.json","graph.json"]
        buf=StringIO()
        D=[list(map(str,row)) for row in exampleD(Q(1),Q(3,5),Q(1,20))]
        with patch("builtins.open",side_effect=[StringIO(json.dumps(D)),StringIO(json.dumps(edges))]),redirect_stdout(buf):
            main()
        assert json.loads(buf.getvalue())["pairing"]=="-1/2"
    finally:
        sys.argv=argv
    return 9


if __name__=="__main__":
    n,b=verify_compiler()
    p,r=three_zones()
    print(f"{n} hidden/observable word comparisons; {b} balance checks")
    print(f"{p} strict/boundary/impossible PSD certificates and 25-state Hankel ranks; {r} five-letter reversal comparisons")
    print(f"{rotations_and_cli()} rational Gram preservation tests; one CLI obstruction")
    print("one strict-positive robust CP-rank gap certificate:",rank_gap())

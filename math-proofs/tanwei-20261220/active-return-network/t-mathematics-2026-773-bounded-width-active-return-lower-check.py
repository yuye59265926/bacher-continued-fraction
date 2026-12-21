"""A296 independent exact replay; Python standard library."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations,product
import importlib.util
from pathlib import Path
import sys


def load():
    if "a296" in sys.modules:
        return sys.modules["a296"]
    path=Path(__file__).with_name("t-tool-2026-bounded-width-active-return-lower.py")
    spec=importlib.util.spec_from_file_location("a296",path)
    mod=importlib.util.module_from_spec(spec)
    sys.modules[spec.name]=mod
    spec.loader.exec_module(mod)
    return mod


a=load()


def experiment(W,inc,k):
    # Independent physical matrix-vector powers, not the energy or the
    # rank-update formula. First 2N moments identify the entire root curve.
    W=dict(W)
    for v,d in inc.items():
        W[0,v]+=d
    n=max(v for u,v in W)+1
    x=[F(1)]+[F(0)]*(n-1)
    out=[x[0]]
    for _ in range(k):
        y=[F(0)]*n
        for (u,v),w in W.items():
            delta=w*(x[u]-x[v])
            y[u]+=delta
            y[v]-=delta
        x=y
        out.append(x[0])
    return tuple(out)


def matches(vertices):
    if not vertices:
        yield ()
        return
    u=vertices[0]
    for v in vertices[1:]:
        for tail in matches(tuple(x for x in vertices[1:] if x!=v)):
            yield ((u,v),)+tail


def signed(s):
    for M in matches(tuple(range(s))):
        for signs in product((-1,1),repeat=len(M)):
            yield tuple((i,j,p) for (i,j),p in zip(M,signs))


def minimax(s):
    es=tuple(combinations(range(s),2))
    h=[a.signed_table(s//2,M) for M in signed(s)]
    cls=[]
    for e in es:
        cls.append(tuple(sum(1<<i for i,row in enumerate(h) if row.get(e,0)==p)
                         for p in (-1,0,1)))
    @lru_cache(None)
    def D(state):
        if state.bit_count()==1:
            return 0
        ans=[]
        for sub in cls:
            children=[state&g for g in sub if state&g]
            if len(children)>1:
                ans.append(1+max(D(c) for c in children))
        return min(ans)
    return D((1<<len(h))-1)


Z=a.weights(2)
assert minimax(2)==1 and minimax(4)==4
Htables=tuple(signed(4))
assert len(Htables)==12
anchor=a.weights(2,Htables[0])
baseline=experiment(anchor,{},17)
single={i:experiment(anchor,{i:F(7,3)},17) for i in range(1,9)}
# Every full passive/single response coincides: equal 18 moments of size 9.
# Every exact cubic fully pooled recovers the different signed matchings.
p=a.pool(range(4))
physical={1+2*i:x for i,x in p.increments.items()}
ref=experiment(Z,physical,3)[-1]
transcripts=[]
for M in Htables:
    W=a.weights(2,M)
    assert experiment(W,{},17)==baseline
    assert all(experiment(W,{v:F(7,3)},17)==x for v,x in single.items())
    cub=experiment(W,physical,3)[-1]
    assert cub==a.cubic(W,physical) and ref==a.cubic(Z,physical)
    H=a.signed_table(2,M)
    assert a.decode(p,cub-ref)=={e:H.get(e,0) for e in combinations(range(4),2)}
    pattern,t=a.pivot_matching(2,lambda i,j:H.get((i,j),0))
    assert a.signed_table(2,pattern)==H
    transcripts.append(t)
assert max(map(len,transcripts))==4

# Even with both leaves of a group changed, the whole mixed response cannot
# see secret edges outside its touched groups when the induced table agrees.
A=((0,1,1),(2,3,-1),(4,5,1))
B=((0,1,1),(2,4,1),(3,5,-1))
WA,WB=a.weights(3,A),a.weights(3,B)
touch={1:F(2,3),3:F(1),4:F(1,2),5:F(7,4)}
assert experiment(WA,touch,25)==experiment(WB,touch,25)
# Changing sign inside the touched pool really changes the exact cubic.
B2=((0,1,-1),(2,4,1),(3,5,-1))
assert experiment(WA,touch,3)[-1]!=experiment(a.weights(3,B2),touch,3)[-1]

H=a.signed_table(3,B)
Z=a.weights(3)
for k in range(2,7):
    cert={}
    qs=a.batch_cover(6,k)
    for U in qs:
        assert len(U)<=k
        plan=a.pool(U)
        changes={1+2*i:x for i,x in plan.increments.items()}
        diff=experiment(WB,changes,3)[-1]-experiment(Z,changes,3)[-1]
        cert.update(a.decode(plan,diff))
    assert cert=={e:H.get(e,0) for e in combinations(range(6),2)}
print("PASS #773/A296: exact minimax 1/4, 12 equal active-single networks, full mixed shielding and cubic pools.")

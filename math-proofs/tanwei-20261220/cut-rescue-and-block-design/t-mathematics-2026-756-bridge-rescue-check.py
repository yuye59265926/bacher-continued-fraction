"""#756 author replay. Adjacent t-tool-2026-bridge-rescue.py only."""
from fractions import Fraction as F
from importlib.util import module_from_spec, spec_from_file_location
from itertools import combinations
from math import comb
from pathlib import Path
from random import Random
from sys import modules

if "a279" in modules:
    T=modules["a279"]
else:
    spec=spec_from_file_location("a279",Path(__file__).with_name("t-tool-2026-bridge-rescue.py"))
    T=module_from_spec(spec)
    modules["a279"]=T
    spec.loader.exec_module(T)


def bit(row,x):
    return (row&x).bit_count()&1


def direct_moments(law):
    k=len(law.core.edges)
    t=law.extra
    m=k+t
    q=F(law.r,m)
    p=F(law.r*(law.r-1),m*(m-1))
    rows=[(tuple(bit(S,x) for x in law.core.masks),w)
          for S,w in enumerate(law.masses) if w]
    assert all(sum(w*row[i] for row,w in rows)==q for i in range(k))
    assert all(sum(w*row[i]*row[j] for row,w in rows)==p
               for i,j in combinations(range(k),2))
    js=[(row,w,law.r-sum(row)) for row,w in rows]
    assert all(0<=a<=t for row,w,a in js)
    assert sum(w*a for row,w,a in js)==t*q
    assert all(sum(w*row[i]*a for row,w,a in js)==t*p for i in range(k))
    assert sum(w*a*(a-1) for row,w,a in js)==t*(t-1)*p
    return q,p


def realize(n,E,D):
    adj=[[] for i in range(n)]
    for j,(a,b) in enumerate(E):
        adj[a].append((b,int(j in D)))
        adj[b].append((a,int(j in D)))
    s={}
    for i in range(n):
        if i in s:
            continue
        s[i]=0
        stack=[i]
        while stack:
            a=stack.pop()
            for b,x in adj[a]:
                z=s[a]^x
                if b in s:
                    assert s[b]==z
                else:
                    s[b]=z
                    stack.append(b)
    return frozenset(j for j,(a,b) in enumerate(E) if s[a]!=s[b])


def check():
    H=T.make_core(4,((0,1),(0,2),(1,2),(0,3),(1,3)))
    Q=T.make_core(5,tuple((i,j) for i in (0,1) for j in (2,3,4)))
    assert H.triangles and not Q.triangles
    assert len(H.pairs)==7 and len(Q.pairs)==7
    try:
        T.certify(H,13) # m=18: even plus triangle, any law impossible.
    except ValueError as e:
        assert "triangle" in str(e)
    else:
        raise AssertionError("unreported Fourier collision")
    outcomes=[]
    for core,t in ((H,14),(Q,12)):
        c=T.certify(core,t)
        assert c is not None and c.verify()
        outcome=direct_moments(c)
        # A path of t actual bridges grafted to vertex 0.
        extra=((0,core.n),)+tuple((i,i+1) for i in range(core.n,core.n+t-1))
        for j in range(30):
            D=frozenset(c.sample_edges(Random(j+61)))
            assert len(D)==c.r and realize(core.n+t,core.edges+extra,D)==D
        outcomes.append(outcome)

    # Test both advertised general guarantees at exact integer edges.
    for core in (H,Q):
        k=len(core.edges)
        t=4000+int(core.triangles!=(k+4000)%2)
        D,existence,iterable=core.bound(t)
        assert existence and iterable and D==7
        c=T.certify(core,t)
        assert c.verify()
        direct_moments(c)

    # Force steps even though this small instance already has positive
    # untruncated density. The routine's stated norm condition is exact.
    theta=[F(0)]+[F(1,652)]*4+[F(0)]*3
    W=T._iterate(theta.copy(),tuple(range(1,5)),F(1,326),fast=False)
    assert all(T._walsh(W)[i]==theta[i] for i in range(1,5))
    assert min(W)>=0 and sum(W)==1
    for s in range(2,81):
        v=s*s+2*s+2
        k=comb(v,2)
        t=s*(s+1)-1
        if (k+t)%2==0:
            t-=1
        m=k+t
        EZ=F(v)-F(v*(v-1),m)
        low=(EZ-s*s)*((s+2)**2-EZ)
        actual=F(4*k*t*(m+1),m*m)
        assert low>=4*s*(s+1)>actual
    return outcomes


if __name__=="__main__":
    print("PASS general bridges, exact q/p, Fourier collision, certificates and threshold controls:",check())

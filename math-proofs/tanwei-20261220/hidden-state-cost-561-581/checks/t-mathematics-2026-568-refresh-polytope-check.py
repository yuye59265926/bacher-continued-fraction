"""Author replay #568/A91. Standard library only."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from contextlib import redirect_stdout
import io
import json
import sys
from refresh_disk import clock, clock_model, regenerate, compile_disk, stationary_projection, _mv, _cli


def oom(T):
    @lru_cache(None)
    def stage(w):
        if not w:return F(1),F(0),F(0)
        return _mv(T[w[-1]],stage(w[:-1]))
    return lambda w:stage(tuple(w))[0]


def actual(R):
    P,p,L=R["P"],R["pi"],R["labels"]
    groups={a:[i for i,b in enumerate(L) if a==b] for a in set(L)}
    @lru_cache(None)
    def stage(w):
        if len(w)==1:return tuple(p[i] for i in groups[w[0]])
        return tuple(sum(x*P[i][j] for i,x in zip(groups[w[-2]],stage(w[:-1])))
                     for j in groups[w[-1]])
    return lambda w:sum(stage(w)) if w else F(1)


def check_eta(eta,depth):
    R=clock_model(eta);P,pi=R["P"],R["pi"]
    n=len(pi)
    assert all(sum(row)==1 for row in P)
    assert all(P[i][j]>=R["certified_refresh"]*pi[j]>0 for i,j in product(range(n),repeat=2))
    assert [sum(pi[i]*P[i][j] for i in range(n)) for j in range(n)]==pi
    p=oom(regenerate(clock(),eta));q=actual(R);count=0
    for k in range(1,depth+1):
        for w in product(range(3),repeat=k):
            assert p(w)==q(w);count+=1
    return count,n


def cuts(p,t):
    @lru_cache(None)
    def f(w):
        return p(w)-t*sum(f(w[:j])*p(w[j:]) for j in range(1,len(w)))
    return lambda w:f(w)/(1-t)**(len(w)-1) if w else F(1)


def identities():
    eta=F(1,2);T=clock()
    for t in [F(0),F(1,5),F(2,5),F(1,2)]:
        p=oom(regenerate(T,eta));d=cuts(p,t);s=oom(regenerate(T,(eta-t)/(1-t)))
        for n in range(1,6):
            for w in product(range(3),repeat=n):
                assert d(w)==s(w)
    for eta in [F(0),F(1,3),F(1,2)]:
        p=oom(regenerate(T,eta));x,y=F(1),F(0)
        for n in range(24):
            w=(1,)+(0,)*n+(1,)
            assert p(w)==F(1,16)*F(1,2)**n*(1+(1-eta)**(n+1)*x)
            x,y=(3*x-4*y)/5,(4*x+3*y)/5


def stationary_controls():
    Q=[[F(0),F(1,3),F(2,3)],[F(0),F(1),F(0)],[F(0),F(0),F(1)]]
    assert stationary_projection(Q,[F(1),F(0),F(0)])==[F(0),F(1,3),F(2,3)]
    Q=[[F(0),F(1)],[F(1),F(0)]]
    assert stationary_projection(Q,[F(1),F(0)])==[F(1,2),F(1,2)]
    try:compile_disk(clock(),F(1,20),1)
    except ValueError:pass
    else:raise AssertionError("coarse polygon proof accepted invalid geometry")
    prev=sys.stdin
    try:
        sys.stdin=io.StringIO('{"eta":"1/2"}');s=io.StringIO()
        with redirect_stdout(s):_cli()
        obj=json.loads(s.getvalue());assert obj["certified_refresh"]=="1/4"
    finally:sys.stdin=prev


if __name__=="__main__":
    identities();stationary_controls()
    ans=[check_eta(F(1,2),7),check_eta(F(1,7),5),check_eta(F(1,20),4)]
    print("PASSED #568/A91: exact word comparisons and positive model sizes",ans,
          "; cut identities 1452; clock scalar formula 72.")

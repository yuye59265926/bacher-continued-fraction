"""Exact author replay of #714/A237, standard library only."""
from fractions import Fraction as F
from importlib.util import spec_from_file_location,module_from_spec
from pathlib import Path
import random
import sys
try:
    import t_tool_2026_reservoir_relay as t
except ModuleNotFoundError:
    name="t_tool_2026_reservoir_relay"
    spec=spec_from_file_location(name,
        Path(__file__).with_name("t-tool-2026-reservoir-relay.py"))
    t=module_from_spec(spec)
    sys.modules[name]=t
    spec.loader.exec_module(t)


def scalar(mu,nu,p=2):
    X,Y=t.canon(mu),t.canon(nu)
    i=j=0
    a,wa=X[i]
    b,wb=Y[j]
    R=F(0)
    while i<len(X):
        w=min(wa,wb)
        R+=w*abs(a[0]-b[0])**p
        wa-=w
        wb-=w
        if not wa:
            i+=1
            if i<len(X):
                a,wa=X[i]
        if not wb:
            j+=1
            if j<len(Y):
                b,wb=Y[j]
    return R


def random_law(r):
    return tuple(((F(r.randrange(-10,12),3),),F(1,4)) for _ in range(4))


def main():
    P=(((0,),1),)
    M=(((-1,),1),)
    N=(((1,),1),)
    for s in (F(1,10),F(1,2),F(3,4),F(1)):
        want=2*s+2*max(2*s-1,0)
        assert t.relay_mixture(P,M,N,s)==want
        assert scalar(t.mix(P,M,s),t.mix(P,N,s))==want
    P=(((0,),F(1,4)),((10,),F(3,4)))
    assert t.relay_mixture(P,M,N,F(1,5))==F(2,5)
    assert t.relay_mixture(P,M,N,F(1,4))==F(5,8)
    r=random.Random(714)
    tests=0
    for _ in range(22):
        P,M,N=map(t.canon,(random_law(r),random_law(r),random_law(r)))
        S=tuple(x for x,w in P)
        D=t.shortest_table(S)
        c=lambda x,y:t.effective(x,y,S,D)
        low=t.direct(M,N,c)
        for s in (F(1,20),F(1,5),F(1,4),F(1,2),F(3,4),F(1)):
            got=t.relay_mixture(P,M,N,s)
            assert got==scalar(t.mix(P,M,s),t.mix(P,N,s))
            if s<=F(1,5):
                assert got==s*low
            tests+=1
    S=((0,9),(0,12),(1,10),(1,12),(3,9),(3,10),
       (5,1),(5,2),(6,0),(6,1),(9,0),(9,2))
    A=((1,0),(0,1),(1,1))
    z=t.local_weight_best(S,A)
    assert (z.squared_constant,z.primal_slope,z.projection_slope,z.rays)==(3,12,4,92)
    P=tuple((s,F(1,12))for s in S)
    E=tuple((s,F(1,12)+F(q,1000))for s,q in zip(S,z.direction))
    c=t.direct(P,E)
    d=sum(scalar([((sum(x*y for x,y in zip(a,s)),),w)for s,w in P],
                 [((sum(x*y for x,y in zip(a,s)),),w)for s,w in E])for a in A)
    assert c==F(12,1000) and d==F(4,1000)
    print("PASS",tests,"exact relay/original quantile comparisons; sharp threshold, "
          "92 local rays, true twelve-site W2 equality")


if __name__=="__main__":
    main()

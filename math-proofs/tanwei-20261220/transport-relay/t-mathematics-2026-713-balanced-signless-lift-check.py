"""Author replay for #713/A236. Exact small cuts, snapping and mass modes."""
from fractions import Fraction as F
from importlib.util import spec_from_file_location,module_from_spec
from itertools import product
from pathlib import Path
import random
import sys
try:
    import t_tool_2026_balanced_signless_lift as t
except ModuleNotFoundError:
    name="t_tool_2026_balanced_signless_lift"
    spec=spec_from_file_location(name,
        Path(__file__).with_name("t-tool-2026-balanced-signless-lift.py"))
    t=module_from_spec(spec)
    sys.modules[name]=t
    spec.loader.exec_module(t)


def objective(u,E):
    return F(sum(abs(u[i]+u[j]) for i,j in E),sum(map(abs,u)))


def direct_layer(n,E):
    C=[u for u in product((-1,0,1),repeat=n) if any(u)]
    best=min(objective(u,E) for u in C if not sum(u))
    for u in C:
        a=sum(u)
        if not a:
            continue
        for v in C:
            b=sum(v)
            if a*b>=0 or any(i and i!=j for i,j in zip(u,v)):
                continue
            best=min(best,objective(tuple(abs(b)*x+abs(a)*y for x,y in zip(u,v)),E))
    return best


def main():
    E=((0,4),(1,4),(2,3),(2,4),(3,4))
    a=t.balanced_condition(5,E)
    assert (a.unnormalized,a.one_balanced_cut,a.normalized)==(F(2,5),F(3,4),F(2,3))
    assert objective(a.witness,E)==F(2,3) and len(a.layers)==2
    rng=random.Random(713)
    for n in range(2,6):
        for _ in range(4):
            E=tuple((i,j) for i in range(n) for j in range(i+1,n)
                    for _ in range(rng.randrange(3)))
            assert t.balanced_condition(n,E).normalized==direct_layer(n,E)
    X=(0,1,3,5,6,9)
    Y=(0,1,2,9,10,12)
    Z=(6,7,9,11,12,13)
    S=t.snap_cells(X,Y,Z)[-1]
    E=t.degree_two_graph(S,((1,0),(0,1),(1,1)))
    g=t.balanced_condition(len(S),E)
    assert g.normalized==F(2,3) and len(g.layers)==1
    d=max((a-x)**2+(b-y)**2 for a,b in S for x,y in S)
    assert d==225
    gap=min(min(b-a for a,b in zip(q,q[1:])) for q in (X,Y,Z))
    assert gap==1
    u=tuple(F(1,12)+F(z,24) for z in g.witness)
    assert min(u)>=0 and sum(u)==1
    tv=F(1,2)*sum(abs(x-F(1,12)) for x in u)
    proj=F(1,2)*sum(abs(u[i]+u[j]-F(1,6)) for i,j in E)
    assert (tv,proj,tv/proj)==(F(1,4),F(1,6),F(3,2))
    c,L,w=t.three_snap_certificate(X,Y,Z)
    assert (c,L,w)==(6,F(21,2),(3,2,2,1))
    h,hs=t.three_snap_mismatch_p2(X,Y,Z)
    assert h==6 and hs==((3,2,6),(5,1))
    assert all((s[0]!=3)+(s[1]!=2)+(sum(s)!=6)>=2 for s in S)
    n=0
    for i,j in product(range(-9,48,2),range(-9,60,2)):
        p=(F(i,4),F(j,4))
        q,err=t.three_snap(p,X,Y,Z)
        assert t.maxnorm(p,q)<=(1+c)*err
        assert sum((x-y)**2 for x,y in zip(p,q))<=L**2*err**2
        n+=1
    print("PASS 16 independent layer cross-checks; mixed two-cut and twelve-site "
          "sharp TV modes;",n,"rational snap tests; optimal H=6, diameter and gap exact")


if __name__=="__main__":
    main()

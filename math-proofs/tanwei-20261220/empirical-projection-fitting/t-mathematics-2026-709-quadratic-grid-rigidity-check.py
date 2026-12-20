"""Exact author replay: parity, compact anchors and power transfer."""
from fractions import Fraction as F
from importlib.util import spec_from_file_location,module_from_spec
from itertools import product
from pathlib import Path
import sys
try:
    import t_tool_2026_quadratic_grid_rigidity as t
except ModuleNotFoundError:
    name="t_tool_2026_quadratic_grid_rigidity"
    spec=spec_from_file_location(name,
        Path(__file__).with_name("t-tool-2026-quadratic-grid-rigidity.py"))
    t=module_from_spec(spec)
    sys.modules[name]=t
    spec.loader.exec_module(t)


def direct(h,s,y):
    X,R=t.parity_cube(s)
    ref=sum(sum((h(abs(sum(a*b for a,b in zip(v,x))-y)) for x in X),F(0))/4 for v in R)
    A=[]
    for x in X:
        A.append(sum(sum((h(abs(j*sum(a*b for a,b in zip(v,x))-y))
                         for j in (-1,1)),F(0))/2 for v in R))
    return ref,tuple(A)


def main():
    a=t.power_anchor_certificate(1,12)
    assert (a.reference,a.exact_cube,a.free_grid_lower,a.gap)==(2,3,3,1)
    b=t.power_anchor_certificate(3,10,F(1,5))
    assert (b.reference,b.exact_cube,b.free_grid_lower,b.gap)==(4,6,F(25,6),F(1,6))
    C=0
    for p in range(1,9):
        h=lambda x:x**p
        for s,y in product((F(1,7),F(1,2),F(3,5)),map(F,(-3,-1,"-1/2",0,"1/2",1,3))):
            f,z=t.parity_costs(h,s,y)
            r,A=direct(h,s,y)
            assert f==r and set(A)=={z}
            C+=1
    for h in (lambda x:x, lambda x:x*x+x, lambda x:max(x-2,0),
              lambda x:x*x+max(x-3,0), lambda x:x**4):
        s,y=t.find_probe(h,height=6)
        q=t.convex_certificate(h,s,y)
        assert q.gap>0 and len(q.observations())==7
        assert direct(h,q.s,q.t)==(q.reference,(q.exact_cube,)*4)
    assert t.find_probe(lambda x:3*x*x,height=6) is None
    try:
        t.power_anchor_certificate(3,10,F(1,10))
    except ValueError:
        pass
    else:
        raise AssertionError("invalid rational Holder bound must be rejected")
    print("PASS",C,"exact parity tables; W1 and W3 positive gaps, five nonquadratic "
          "oracles (including flat interval), quadratic and Holder countercontrols")


if __name__=="__main__":
    main()

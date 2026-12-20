"""Exact small example and author's numerical cross-checks for #706/A229."""
from fractions import Fraction as F
from importlib.util import spec_from_file_location,module_from_spec
from math import isclose, sqrt
from pathlib import Path
import random
import sys
try:
    import t_tool_2026_two_axis_imbalanced_w2 as tool
except ModuleNotFoundError:
    name="t_tool_2026_two_axis_imbalanced_w2"
    spec=spec_from_file_location(name,
        Path(__file__).with_name("t-tool-2026-two-axis-imbalanced-w2.py"))
    tool=module_from_spec(spec)
    sys.modules[name]=tool
    spec.loader.exec_module(tool)


def costs(X,Y,q,r,c):
    """Compute costs by direct two transport endpoints, no spectral formula."""
    aq=min(q,r)
    br=max(q+r-1,0)
    T=lambda t:(t,q-t,r-t,1-q-r+t)
    D=[(x[0]-y[0],x[1]-y[1]) for x in X for y in Y]
    P=[x*x for x,y in D]
    Q=[y*y for x,y in D]
    G=[(x*x+y*y-2*c*x*y)/(1-c*c) for x,y in D]
    def cost(A,t):
        return sum(w*d for w,d in zip(T(t),A))
    return min(cost(G,t) for t in (aq,br)),sum(min(cost(A,t) for t in (aq,br)) for A in (P,Q))


def exact_checks():
    q=F(1,5)
    c=F(1,2)
    U=(F(9,2),F(2))
    V=(F(11,2),F(-2))
    X=(tuple((1-q)*z for z in U),tuple(-q*z for z in U))
    Y=(tuple((1-q)*z for z in V),tuple(-q*z for z in V))
    assert costs(X,Y,q,q,c)==(F(112,25), F(28,25))
    X=((F(1),F(1)),(-F(1),-F(1)))
    Y=((F(1),-F(1)),(-F(1),F(1)))
    assert costs(X,Y,F(1,2),F(1,2),F(1,2))==(F(16,3),0)
    for gap in [F(1,4),F(1,2),F(3,5)]:
        a=(1-gap)/2
        X=((1-a,1-a),(-a,-a))
        Y=((1-a,a-1),(-a,a))
        P,Q=costs(X,Y,a,a,F(0))
        assert Q>0 and P/Q==1+1/gap
    assert costs(((F(0),0),(F(0),0)),((F(1),-F(1)),(F(0),0)),F(0),F(1,3),F(1,2))==(F(4,3),F(2,3))


def main():
    exact_checks()
    rng=random.Random(706)
    attained=0
    points=0
    for c in (0,.07,.25,.5,.84,.99,.999):
        for q in (0,.002,.025,.1,.2,.33,.449,.499):
            upper=tool.uniform_squared(1-2*q,c)
            for r in (q,q+(.5-q)*.01,q+(.5-q)*.2,q+(.5-q)*.6,.5):
                fixed=tool.condition_squared(q,r,c)
                assert fixed<=upper*(1+1e-11)
                R=sqrt(q*(1-q)*r*(1-r))
                if c==0 and q>0:
                    assert isclose(fixed,2*R/(2*R-q),rel_tol=1e-12)
                p=tool.witness(q,r,c)
                for e in (p,tool.witness(r,q,c)):
                    a,b=costs(e.x,e.y,e.q,e.r,c)
                    assert b>0
                    assert isclose(a/b,fixed,rel_tol=1e-9)
                    attained+=1
                for _ in range(15):
                    X=tuple(tuple(rng.gauss(0,1) for _ in range(2)) for _ in range(2))
                    Y=tuple(tuple(rng.gauss(0,1) for _ in range(2)) for _ in range(2))
                    a,b=costs(X,Y,q,r,c)
                    assert a<=fixed*b*(1+1e-10)
                    points+=1
    assert tool.condition_squared(.5,.5,.5)==float("inf")
    assert tool.uniform_squared(1,0)==1
    assert tool.uniform_squared(.999999,0)>2
    assert isclose(tool.uniform_squared(.6,.5),4)
    print("PASS exact rational case and checkerboard; %d attained fixed-mass ratios, "
          "%d direct-coupling controls; orthogonal formula, Dirac jump and angle"
          %(attained,points))


if __name__=="__main__":
    main()

"""Exact author replay: polygonal quantile gaps and countercontrols."""
from fractions import Fraction as F
from importlib.util import spec_from_file_location,module_from_spec
from pathlib import Path
import sys
try:
    import t_tool_2026_arc_chord_quantiles as t
except ModuleNotFoundError:
    name="t_tool_2026_arc_chord_quantiles"
    spec=spec_from_file_location(name,
        Path(__file__).with_name("t-tool-2026-arc-chord-quantiles.py"))
    t=module_from_spec(spec)
    sys.modules[name]=t
    spec.loader.exec_module(t)


def main():
    X=((0,0),(1,0),(1,1))
    M,N=((0,1),),((2,1),)
    n=0
    for j in range(1,18):
        s=F(j,100)
        a,b,c=t.distances(X,((0,2,F(1,2)),),(),M,N,s)
        assert a==4*(s/(1-s))**2*(1-F(4,3)*s)
        assert c==F(4,3)*s**3/(1-s)**2
        assert b==a-c
        U,V=((0,F(1,2)),(1,F(1,2))),((1,F(1,2)),(2,F(1,2)))
        assert t.corner_separation(U,V,1)==0
        assert t.distances(X,((0,2,F(1,2)),),(),U,V,s)[2]==0
        J,K=((0,F(3,4)),(1,F(1,4))),((1,F(1,4)),(2,F(3,4)))
        assert t.corner_separation(J,K,1)==F(1,2)
        assert t.distances(X,((0,2,F(1,2)),),(),J,K,s)[2]==F(1,6)*s**3/(1-s)**2
        assert t.distances(X,((0,1,F(1,3)),(1,2,F(2,3))),(),M,N,s)[2]==F(3,2)*s**3/(1-s)**2
        assert t.distances(X+((2,1),),((0,3,F(1,3)),),(),M,((3,1),),s)[2]==6*s**3/(1-s)**2
        n+=5
    try:
        t.chart(((0,0),(1,0),(F(2,5),F(4,5))))
    except ValueError:
        pass
    else:
        raise AssertionError("an obtuse arc may not use monotone quantiles")
    assert t.cubic_coefficient(F(1,2),F(1,2),0,F(1,2))==F(1,6)
    # At obtuse cosine -3/5, reversing the crossed block of length s
    # gains |cos|*s*h^2/3 exactly; this falsifies the monotone cost.
    s=F(1,10)
    h=2*s/(1-s)
    diff=2*F(3,5)*s*(h*h/3-h*h/6)
    assert diff==F(4,5)*s**3/(1-s)**2
    print("PASS",n,"exact arclength/ambient polygon comparisons, "
          "atomic crossing gate, two corners, obtuse monotone-failure countercontrol")


if __name__=="__main__":
    main()

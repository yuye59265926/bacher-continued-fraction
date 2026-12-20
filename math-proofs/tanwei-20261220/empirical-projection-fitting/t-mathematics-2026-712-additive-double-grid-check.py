"""Exact replay for #712/A235, finite three-direction catalogue."""
from fractions import Fraction as F
from importlib.util import spec_from_file_location,module_from_spec
from itertools import combinations
from pathlib import Path
import sys
try:
    import t_tool_2026_additive_double_grid as t
except ModuleNotFoundError:
    name="t_tool_2026_additive_double_grid"
    spec=spec_from_file_location(name,
        Path(__file__).with_name("t-tool-2026-additive-double-grid.py"))
    t=module_from_spec(spec)
    sys.modules[name]=t
    spec.loader.exec_module(t)


def main():
    expected={
        2:(((2,),1,0,1,0,0),),
        3:(((3,),4,1,3,0,0),),
        4:(((2,2),33,8,25,0,0),((4,),31,2,29,0,0)),
        5:(((2,3),292,24,232,36,0),((5,),293,13,245,35,0))}
    for k,C in expected.items():
        assert t.classify_small(k)==C
    assert sum(r[1] for v in expected.values() for r in v)==654
    # Y and Z cover exactly the complementarity class required by distinct sites.
    X,Y,Z=t.EXAMPLE
    E=t.triples(X,Y,Z)
    assert len(E)==12 and t.small_matching(E,6) is None
    P=t.candidate_pairings(E,6)
    C=t.arithmetic(P)
    assert C.realizable and C.forced==E
    assert t.bipartite(P,12)[1]==((tuple(range(12)),True),)
    sites=sorted((X[i],Y[j]) for i,j,k in E)
    three=((0,9),(0,12),(3,9))
    assert all(p in sites for p in three)
    assert all(a==c or b==d or a+b==c+d for (a,b),(c,d) in combinations(three,2))
    assert t.triples(*t.realize(P))==E
    M=t.NEAR_MATCH
    for j,q in enumerate((X,Y,Z)):
        assert sorted(m[j] for m in M)==sorted(q)
    assert sorted(x+y-z for x,y,z in M)==[-1,0,0,0,0,1]
    W=t.projected_sites(M)
    for p in (1,2,3,4,7):
        c=F(0)
        for j,q in enumerate((X,Y,Z)):
            pred=sorted(a if j==0 else b if j==1 else a+b for a,b in W)
            c+=sum(abs(a-b)**p for a,b in zip(pred,sorted(q)))/6
        assert c==F(1,3**p)
    print("PASS 654 canonical pairings through N=5; unique 12-site N=6, "
          "construction from kernel, odd cycle, exact Wp costs for 5 powers")


if __name__=="__main__":
    main()

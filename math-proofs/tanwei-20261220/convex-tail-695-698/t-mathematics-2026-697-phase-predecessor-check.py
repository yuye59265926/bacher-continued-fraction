"""Author exact replay #697/A220."""
from fractions import Fraction as Q
from itertools import product
try:
    import t_tool_2026_phase_predecessor as T
except ModuleNotFoundError:
    from importlib.util import spec_from_file_location,module_from_spec
    from pathlib import Path
    spec=spec_from_file_location("t_tool_2026_phase_predecessor",
        Path(__file__).with_name("t-tool-2026-phase-predecessor.py"))
    T=module_from_spec(spec)
    spec.loader.exec_module(T)

def main():
    sample=finite=calc=separation=returns=0
    cases=[
        (Q(1,2),Q(1,3),Q(5,7),(Q(4,7),Q(3,7))),
        (Q(1,2),Q(2,5),Q(8,11),(Q(6,11),Q(5,11))),
        (Q(2,3),Q(3,5),Q(121,135),(Q(2,3),Q(3,5))),
        (Q(1,3),Q(1,4),Q(7,12),(Q(1,3),Q(1,4))),
        (Q(3,5),Q(1,2),Q(91,107),(Q(75,107),Q(64,107))),
    ]
    for r,s,m,z in cases:
        ans,vs,diag=T.exact_min_phase(r,s)
        assert ans==m and vs==(z,)
        calc+=diag[1]
        beta,forms=T.finite_forms(r,s)
        for i,j in product(range(16),repeat=2):
            x=r+(beta-r)*Q(i,15);y=s+(beta-s)*Q(j,15)
            P=T.phase_predecessor(x,y,r,s)
            assert T.maximize_under_one(forms,x,y)==P and P>=m
            finite+=1
        for i,j in product(range(11),repeat=2):
            x=r+(1-r)*Q(i,11);y=s+(1-s)*Q(j,11)
            assert T.phase_predecessor(x,y,r,s)>=m
            sample+=1
    r,s,x0,y0,m=Q(1,2),Q(1,3),Q(4,7),Q(3,7),Q(5,7)
    X=[x0*r**i for i in range(35)]
    Y=[y0*s**i for i in range(28)]
    events=set(X+Y+[x+y for x in X for y in Y])
    for W in events:
        if not 0<W<Q(1,4):
            continue
        x=T.strict_below(W,x0,r)/W;y=T.strict_below(W,y0,s)/W
        gap=T.phase_predecessor(x,y,r,s)-m
        assert gap>=W/15876
        separation+=1
    for n,j in product(range(1,90),range(1,65)):
        a,b=r**n,s**j
        h=max(a,b)/min(a,b)
        if h>=Q(21,20):
            continue
        W=min(a,b)/h
        x,y=x0*a/W,y0*b/W
        assert r<x<1 and s<y<1 and x+y>1
        assert m<=T.phase_predecessor(x,y,r,s)<=m*h*h
        returns+=1
    assert returns>5
    print(f"exact arrangement vertices={calc}; finite-form grid agreements={finite}; "
          f"full-phase grid checks={sample}; genuine event separations={separation}; "
          f"exact perturbed returns={returns}")
if __name__=="__main__":
    main()

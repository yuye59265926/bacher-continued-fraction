"""Author replay for #707/A230. Exact Fraction controls, stdlib only."""
from fractions import Fraction as F
from importlib.util import spec_from_file_location,module_from_spec
from itertools import combinations
from pathlib import Path
import sys
try:
    import t_tool_2026_trimmed_empirical_fit as t
except ModuleNotFoundError:
    name="t_tool_2026_trimmed_empirical_fit"
    spec=spec_from_file_location(name,
        Path(__file__).with_name("t-tool-2026-trimmed-empirical-fit.py"))
    t=module_from_spec(spec)
    sys.modules[name]=t
    spec.loader.exec_module(t)


def det(A):
    if not A: return 1
    return sum((-1)**j*a*det([r[:j]+r[j+1:] for r in A[1:]])
               for j,a in enumerate(A[0]))


def observed(axes,sites,w):
    out=[]
    for a in axes:
        z={}
        for x,p in zip(sites,w):
            y=sum(a0*x0 for a0,x0 in zip(a,x))
            z[y]=z.get(y,F(0))+p
        out.append(tuple(sorted(z.items())))
    return tuple(out)


def main():
    # Independent analytic lower bound: nearest gap merging on each clean row;
    # incompatible retained means forbid every triple with the replaced row.
    data=[((1,0),[(0,F(1,3)),(2,F(1,3)),(3,F(1,3))]),
          ((0,1),[(0,F(1,3)),(2,F(1,3)),(3,F(1,3))]),
          ((1,1),[(0,F(1,3)),(4,F(1,3)),(6,F(1,3))]),
          ((1,-1),[(100,1)])]
    a=t.fit(data,k=2,keep=3)
    assert a.cost==1 and a.retained==(0,1,2)
    assert a.sites==((0,0),(F(5,2),F(5,2))) and a.weights==(F(1,3),F(2,3))
    # Two atoms cannot fit all four finite empirical sites; a 3-site optimal fit
    # shares the original N=4 grid and merges only the last two on each row.
    data3=[(s,[(p*m,F(1,4)) for p in (0,4,6,7)])
           for s,m in [((1,0),1),((0,1),1),((1,1),2)]]
    b=t.fit(data3,k=3)
    assert b.cost==F(3,4) and b.weights==(F(1,4),F(1,4),F(1,2))
    assert set(b.sites)=={(0,0),(4,4),(F(13,2),F(13,2))}
    # A QP with a feasible strict order but an optimum on an order boundary.
    q=(F(1,2),F(1,2))
    R=[t.row(a,[(v,F(1,2)),(-v,F(1,2))])
       for a,v in [((1,0),F(1,2)),((0,1),F(5)),((1,-1),F(1,2))]]
    def inverse(f):
       return tuple(2*sum(mat[i][j]*f[h+j] for j in range(2))/3
                    for h in (0,2) for i in range(2))
    mat=((2,1),(1,2))
    cost,sites=t._search(R,q,(((0,1),(0,1),(0,1)),),inverse,None)
    assert cost==F(83,8) and sites==(F(-11,4),F(-11,4),F(11,4),F(11,4))
    # CDF vertices are not obtained by independently reusing atom weights.
    R=[t.row((1,0),[(0,F(1,5)),(1,F(4,5))]),
       t.row((0,1),[(0,F(1,4)),(1,F(3,4))])]
    assert (F(1,5),F(1,4),F(11,20)) in t.templates(R,3)

    # Integer determinant check through 3x3 and classification of det=2.
    V=[tuple((i>>j)&1 for j in range(3)) for i in range(1,8)]
    maxd=0
    for A in combinations(V,3):
        d=abs(det(A))
        maxd=max(maxd,d)
        if d==2:
            assert {sum(r) for r in A}=={2}
    assert maxd==2
    assert all(abs(det(A))<=1 for A in combinations(((1,0),(0,1),(1,1)),2))

    # Fixed-support CDF determinant obstruction; free support rounds exactly.
    X=((0,0,0,7),(0,1,1,7),(1,0,1,7),(1,1,0,7))
    A=((1,0,0,0),(0,1,0,0),(0,0,1,0),(1,0,0,2),(0,0,0,1))
    w=(F(1,4),)*4
    y,v=t.round_noiseless_four(X,w,A,2)
    assert len(v)==2 and v==(F(1,2),F(1,2))
    assert observed(A,X,w)==observed(A,y,v)
    w=tuple(F(i,16) for i in (1,3,5,7))
    y,v=t.round_noiseless_four(X,w,A,8)
    assert len(v)==4 and all((8*p).denominator==1 for p in v)
    assert observed(A,X,w)==observed(A,y,v)
    # Non-grid marginals are not admissible; add a separating row.
    try:
        t.round_noiseless_four(X,w,A+((1,2,4,0),),8)
    except ValueError:
        pass
    else:
        raise AssertionError("rounder must reject separated half-grid marginals")
    print("PASS exact trimmed 2-site and 3-site fits, active cone, "
          "35 determinant checks, 2 noiseless grid roundings, domain countercontrol",
          a.quadratic_subproblems,b.quadratic_subproblems)


if __name__=="__main__":
    main()

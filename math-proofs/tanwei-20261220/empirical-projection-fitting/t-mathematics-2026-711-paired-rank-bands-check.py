"""Exact author replay for #711/A234, stdlib only."""
from fractions import Fraction as F
from importlib.util import spec_from_file_location,module_from_spec
from itertools import combinations,product
from pathlib import Path
import sys
try:
    import t_tool_2026_paired_rank_bands as t
except ModuleNotFoundError:
    name="t_tool_2026_paired_rank_bands"
    spec=spec_from_file_location(name,
        Path(__file__).with_name("t-tool-2026-paired-rank-bands.py"))
    t=module_from_spec(spec)
    sys.modules[name]=t
    spec.loader.exec_module(t)


def independent_column_solution(S,m,k):
    """Solve balanced band marginals; reject dependent columns."""
    A=[[F(s[j]==r) for s in S]+[F(1,k)] for j in range(m) for r in range(k)]
    w=len(S)
    for j in range(w):
        p=next((i for i in range(j,len(A)) if A[i][j]),None)
        if p is None:
            return None
        A[j],A[p]=A[p],A[j]
        a=A[j][j]
        A[j]=[x/a for x in A[j]]
        for i in range(len(A)):
            if i!=j and A[i][j]:
                a=A[i][j]
                A[i]=[v-a*z for v,z in zip(A[i],A[j])]
    if any(row[-1] for row in A[w:]):
        return None
    q=tuple(row[-1] for row in A[:w])
    return q if all(v>0 for v in q) else None


def main():
    R=t.example()
    S=t.allowed_cells(R)
    assert len(S)==10
    assert t.hard_cover(R) is None
    Q=t.soft_cover(R)
    assert Q.cost==1
    assert Q.sites==((0,0),(1,4),(5,3))
    assert t.endpoint_w1_baseline(R)==4
    assert t.endpoint_w1_baseline(R)+2*Q.cost/3==F(14,3)
    ct=0
    for n in range(1,7):
        sols=[]
        for U in combinations(S,n):
            q=independent_column_solution(U,4,3)
            ct+=1
            if q is not None:
                sols.append(q)
        if n<=5:
            assert not sols
        else:
            assert (F(1,6),)*6 in sols
    assert ct==847
    # A convex hexagon: odd/even alternating groups select every band rank.
    hexagon=((-2,0),(-1,-2),(1,-2),(2,0),(1,2),(-1,2))
    axes=((1,0),(0,1),(1,1),(1,-1),(2,3),(3,-5))
    H=t.paired_rows(hexagon,axes)
    for parity in (0,1):
        Y=hexagon[parity::2]
        for a,J in H:
            assert all(l<=z<=u for z,(l,u) in zip(sorted(t.dot(a,v) for v in Y),J))
    # All rational padded examples have separated bands and no grid fit.
    for k in (3,4,5,6):
        X,W=t.padded_example(k)
        assert len(set(X))==k+3
        assert t.hard_cover(W) is None
        for a,J in W:
            assert all(u<l for (_,u),(l,_) in zip(J,J[1:]))
            assert all(sum(l<=t.dot(a,x)<=u for x in X)==2 for l,u in J)
    print("PASS 10 feasible signatures, sharp planar W1 4 versus 14/3, "
          "847 sparse support checks, convex alternation, padded k=3..6")


if __name__=="__main__":
    main()

"""A345: complete optimal zero-mask recognition in #821's window.

Requires t-tool-2026-near-dense-uniform-coupling.py from A344, same directory.
Input zeros are actual zeros, not merely a subset of forbidden cells.
Rows/columns are represented by 0-based labels. All returned weights are
for normalized M=mP. Classifies attainment of the A344 global optimum,
not the best spectral value when the mask fails the classification.
"""
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

A=run_path(str(Path(__file__).with_name("t-tool-2026-near-dense-uniform-coupling.py")))
high_x=A["high_x"]
optimal=A["optimal"]
Quad=A["Quad"]


def _validated(m,zeros):
    Z=set()
    for i,j in zeros:
        if (not isinstance(i,int) or not isinstance(j,int)
                or not 0<=i<m or not 0<=j<m or (i,j) in Z):
            raise ValueError("invalid or duplicate cell label")
        Z.add((i,j))
    s=len(Z)-m
    high_x(m,s)
    R=[set() for _ in range(m)]
    C=[set() for _ in range(m)]
    for i,j in Z:
        R[i].add(j)
        C[j].add(i)
    X={i for i in range(m) if len(R[i])==2}
    Y={j for j in range(m) if len(C[j])==2}
    return Z,s,R,C,X,Y


def classify(m,zeros):
    """Returns (status, details). 'paired'/'separate' are YES certificates."""
    Z,s,R,C,X,Y=_validated(m,zeros)
    if (len(X)!=s or len(Y)!=s or any(len(c) not in (1,2) for c in R+C)):
        return "degree",None
    B=set().union(*(R[i] for i in X))
    D=set().union(*(C[j] for j in Y))
    if len(B)!=2*s or len(D)!=2*s:
        return "overlap",None
    E={(i,j) for i,j in Z if i in X and j in Y}
    t=len(E)
    if 0<t<s:
        return "mixed",t
    if t==s:
        return "paired",t
    if m-3*s==1:
        return "single_residual",t
    return "separate",t


def separate_oracle(m,s):
    """Canonical separate-P3 table, with O(1) cell access."""
    x=high_x(m,s)
    r=m-3*s
    if r==1:
        raise ValueError("single_residual case cannot be optimal")
    y=(1-2*(s-1)*x)/(m-2*s)
    H=2*s*(1-(s-1)*x)/(m-s)
    h=H/(2*s)
    w=(1-H-s*y)/(r-1) if r>=2 else None

    def cell(i,j):
        if i>j:
            i,j=j,i
        if i<s:
            if s<=j<3*s:
                return 0 if (j-s)//2==i else x
            return y
        if i<3*s:
            return h
        return 0 if i==j else w
    return 2*x*x,cell


def optimal_for_mask(m,zeros):
    """Exact globally optimal matrix for this zero mask, or None."""
    zeros=tuple(map(tuple,zeros))
    status,t=classify(m,zeros)
    if status not in ("paired","separate"):
        return None
    Z,s,R,C,X,Y=_validated(m,zeros)
    rows=sorted(X)
    if status=="paired":
        cols=[next(iter(R[i]&Y)) for i in rows]
        lrow=[next(iter(C[j]-X)) for j in cols]
        lcol=[next(iter(R[i]-Y)) for i in rows]
        rho,U=optimal(m,m+s)
        cell=lambda i,j:U[i][j]
    else:
        cols=sorted(Y)
        lrow=[t for j in cols for t in sorted(C[j])]
        lcol=[t for i in rows for t in sorted(R[i])]
        rho,cell=separate_oracle(m,s)
    rows=rows+lrow
    cols=cols+lcol
    O=set(range(m))-set(rows)
    rows+=sorted(O)
    cols += [next(iter(R[i])) for i in sorted(O)]
    assert len(set(cols))==len(set(rows))==m
    Z=relabel(m,rows,cols,cell)
    return rho,Z


def relabel(m,rows,cols,cell):
    """No numerical dependency: reindex a cell oracle using two permutations."""
    M=[[0]*m for _ in range(m)]
    for i in range(m):
        for j in range(m):
            M[rows[i]][cols[j]]=cell(i,j)
    return tuple(map(tuple,M))


def mixed_squared_penalty(m,s):
    """Certified positive excess in rho^2 for a mixed degree-valid mask."""
    x=high_x(m,s)
    if s<2:
        raise ValueError("mixed case requires at least two high rows")
    y=(1-2*(s-1)*x)/(m-2*s)
    w=(s-1)*m*x/s
    C=F((s-1)**2,s)/w+F(m-s,m*s)/(1-w)
    return (y-x)*(y-x)/(4*C)

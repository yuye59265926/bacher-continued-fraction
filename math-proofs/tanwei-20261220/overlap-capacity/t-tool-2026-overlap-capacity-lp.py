"""A293: sparse exact capacity LP certificates for two measured vertices.

No tails, arbitrary number of internally disjoint path corridors. All inputs
are exact rationals (positive actual eigenvalues, not negative resolvent
poles). The model may allow arbitrary specified hidden lengths or templates.
No general solver or fitting from noisy curves is included.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import combinations
from math import isqrt, prod


def _q(x):
    if isinstance(x,float):
        raise ValueError("supply exact int, Fraction, or str")
    return F(x)


def _ordered(poles):
    p=tuple(map(_q,poles))
    if not p or p[0]<=0 or any(x>=y for x,y in zip(p,p[1:])):
        raise ValueError("strictly increasing positive eigenvalues required")
    return p


def _rows(p,reps):
    rows=tuple(tuple(map(_q,x)) for x in reps)
    if len(rows)!=len(p) or any(A<=0 or B<=0 or A*B<C*C for A,B,C in rows):
        raise ValueError("invalid row count or no-tail PSD")
    return rows


@dataclass(frozen=True)
class Family:
    poles: tuple
    templates: tuple
    cols: tuple      # sparse signed residues as tuples of (index,value)


def family(poles,*,lengths=None,groups=None):
    p=_ordered(poles)
    if (lengths is None)==(groups is None):
        raise ValueError("supply either lengths or groups")
    if lengths is not None:
        sizes=tuple(sorted(set(lengths)))
        if not sizes or any(type(k) is not int or not 1<=k<=len(p) for k in sizes):
            raise ValueError("group sizes count internal vertices")
        js=tuple(J for k in sizes for J in combinations(range(len(p)),k))
    else:
        js=tuple(sorted(set(tuple(sorted(J)) for J in groups)))
        if any(not J or any(type(i) is not int for i in J) or len(set(J))!=len(J)
               or J[0]<0 or J[-1]>=len(p) for J in js):
            raise ValueError("invalid explicit distinct pole group")
    cols=tuple(tuple((i,F(1)/prod((p[j]-p[i]) for j in J if j!=i)) for i in J) for J in js)
    return Family(p,js,cols)


def _static(p,rows,high_diag,direct):
    k=_q(direct)
    a=sum(A/x for x,(A,B,C) in zip(p,rows))
    b=sum(B/x for x,(A,B,C) in zip(p,rows))
    h=k+sum(C/x for x,(A,B,C) in zip(p,rows))
    if k<0 or h<=0:
        raise ValueError("invalid direct edge or static coupling")
    if high_diag is None:
        return a+h,b+h,k
    u,v=map(_q,high_diag)
    if u<=a or v<=b or (u-a)*(v-b)!=h*h:
        raise ValueError("static positive zero mode failed")
    return u,v,k


@dataclass(frozen=True)
class EndpointSplit:
    slots: tuple
    q: tuple
    A: F
    B: F
    quadratic: tuple | None  # for first left allocation; else proportional


@dataclass(frozen=True)
class Realization:
    high: tuple
    paths: tuple           # (group of pole indices, Q); duplicates allowed
    throughput: tuple
    splits: tuple


def primal(fam,reps,coeffs,*,high_diag=None,direct=0):
    """Certify active physical realization and return exact channel descriptors.

    coeffs maps template tuples (indices into fam.poles) to nonnegative Q.
    A strict quadratic is represented as coefficients, not a floating root.
    """
    p=fam.poles
    rows=_rows(p,reps)
    high=_static(p,rows,high_diag,direct)
    index=dict(zip(fam.templates,fam.cols))
    logical=[]
    inc=[[] for _ in p]
    for J,t in coeffs.items():
        t=_q(t)
        if J not in index or t<0:
            raise ValueError("invalid template or nonnegative coefficient")
        if t:
            j=len(logical)
            logical.append((J,t))
            for i,c in index[J]:
                inc[i].append((j,t*c))
    marks=set()
    H=[]
    for active,(A,B,C) in zip(inc,rows):
        h=sum(abs(x) for _,x in active)
        H.append(h)
        if not active or sum(x for _,x in active)!=C or h*h>A*B:
            raise ValueError("cross, capacity, or activation failed")
        if len(active)==1 and h*h<A*B:
            marks.add(active[0][0])
    final=[]
    for j,(J,t) in enumerate(logical):
        final.extend([(J,t/2)]*2 if j in marks else [(J,t)])
    inc=[[] for _ in p]
    for j,(J,t) in enumerate(final):
        for i,x in index[J]:
            inc[i].append((j,abs(t*x)))
    splits=[]
    for h,cell,(A,B,C) in zip(H,inc,rows):
        slots,q=zip(*cell)
        poly=None if h*h==A*B else (B,-(A*B+q[0]**2-(h-q[0])**2),A*q[0]**2)
        splits.append(EndpointSplit(slots,q,A,B,poly))
    return Realization(high,tuple(final),tuple(H),tuple(splits))


def _sqrt_exact(x):
    a,b=isqrt(x.numerator),isqrt(x.denominator)
    if a*a!=x.numerator or b*b!=x.denominator:
        raise ValueError("capacity irrational: give a certified rational upper envelope")
    return F(a,b)


@dataclass(frozen=True)
class Verdict:
    kind: str
    objective_upper: F


def dual(fam,reps,x,y,z=None,*,upper=None):
    """Verify a Farkas or activation obstruction; bad certificates raise ValueError."""
    rows=_rows(fam.poles,reps)
    n=len(rows)
    x,y=tuple(map(_q,x)),tuple(map(_q,y))
    zz=(F(0),)*n if z is None else tuple(map(_q,z))
    if any(len(a)!=n for a in (x,y,zz)) or min(y+zz)<0:
        raise ValueError("dual shape or nonnegativity failed")
    if upper is not None:
        U=tuple(map(_q,upper))
        if len(U)!=n or any(u<=0 or u*u<A*B for u,(A,B,C) in zip(U,rows)):
            raise ValueError("incorrect rational upper envelope")
    else:
        U=tuple(_sqrt_exact(A*B) if y[i] else F(0) for i,(A,B,C) in enumerate(rows))
    for col in fam.cols:
        if sum(x[i]*c+(y[i]-zz[i])*abs(c) for i,c in col)<0:
            raise ValueError("dual inequality fails for an allowed template")
    bound=sum(x_i*C+y_i*u for x_i,y_i,u,(A,B,C) in zip(x,y,U,rows))
    if z is None:
        if bound>=0:
            raise ValueError("not a strict capacity obstruction")
        return Verdict("capacity",bound)
    if sum(zz)<1 or bound>0:
        raise ValueError("not an obstruction to positive activation")
    return Verdict("activation",bound)


@dataclass(frozen=True)
class Cut:
    psi: F
    kappa: F
    lower_throughput: F
    x: tuple
    y: tuple


def quartic_cut(poles,cross,h):
    """For the all-four template class, h=0-based cut pole index."""
    p,c=_ordered(poles),tuple(map(_q,cross))
    if len(c)!=len(p) or not 0<h<len(p)-1:
        raise ValueError("choose an interior pole and a matching cross table")
    x=p[h]
    P=tuple((max(x-u,F(0)))**2 for u in p)
    ell=tuple(-1 if i>h else 1 if i<h else 0 for i in range(len(p)))
    vals=[F(0)]
    if len(p)-1-h>=3:
        vals.append(2/(x-p[h-1])**2)
    if h>=3:
        vals.append(2/(p[h+1]-x)**2)
    k=max(vals)
    w=tuple(k*v-e for v,e in zip(P,ell))
    y=tuple(F(i==h) for i in range(len(p)))
    return Cut(sum(v*u for v,u in zip(c,P)),k,-sum(v*u for v,u in zip(c,w)),w,y)


@dataclass(frozen=True)
class LP:
    objective: tuple
    A_ub: tuple
    b_ub: tuple
    A_eq: tuple
    b_eq: tuple


def activation_lp(fam,cross,capacity):
    """External LP form: minimize objective, variables nonnegative (last=eta)."""
    c,u=tuple(map(_q,cross)),tuple(map(_q,capacity))
    n=len(fam.poles)
    if len(c)!=n or len(u)!=n or min(u)<=0:
        raise ValueError("strict positive exact rational capacities required")
    V=[[F(0)]*len(fam.cols) for _ in range(n)]
    for j,col in enumerate(fam.cols):
        for i,v in col:
            V[i][j]=v
    W=[tuple(abs(x) for x in row) for row in V]
    return LP((F(0),)*len(fam.cols)+(F(-1),),
              tuple(row+(F(0),) for row in W)+tuple(tuple(-v for v in row)+(F(1),) for row in W),
              u+(F(0),)*n,tuple(tuple(row)+(F(0),) for row in V),c)

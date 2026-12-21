"""A291: exact feasibility and algebraic reconstruction for two-port short paths.

Rows R_i=(A_i,B_i,C_i) are known for eigenvalues lambda_i>0. No tails,
only parallel one/two-interior-node paths and optional direct measured edge.
Standard library. Irrational endpoint allocations are issued as a quadratic
root descriptor; this script does not fit data or choose a floating root.
"""
from collections import deque
from dataclasses import dataclass
from fractions import Fraction as F


def _f(x):
    if isinstance(x,float):
        raise ValueError("supply exact int, str, or Fraction")
    return F(x)


@dataclass(frozen=True)
class Path:
    low: int
    high: int | None
    magnitude: F


@dataclass(frozen=True)
class Split:
    slots: tuple       # path indices, ordered for this pole
    magnitudes: tuple
    A: F
    B: F
    polynomial: tuple | None  # coefficients for first left-side allocation
    # If polynomial is None, all left allocations are A*q/sum(q).
    # If polynomial exists, x_1 is either root; others share A-x_1 ∝ q.


@dataclass(frozen=True)
class Plan:
    poles: tuple
    high: tuple        # high diagonal (D_aa,D_bb), and positive direct magnitude
    paths: tuple
    splits: tuple


def _read(poles, reps):
    lam=tuple(map(_f,poles))
    rows=tuple(tuple(map(_f,r)) for r in reps)
    if not lam or len(lam)!=len(rows) or lam[0]<=0 or any(u>=v for u,v in zip(lam,lam[1:])):
        raise ValueError("ordered distinct positive eigenvalues and matching rows required")
    if any(A<=0 or B<=0 or A*B<C*C for A,B,C in rows):
        raise ValueError("invalid residue row for a no-tail short corridor")
    return lam, rows


def _high(lam, rows, high_diag, direct):
    k=_f(direct)
    if k<0:
        raise ValueError("direct magnitude cannot be negative")
    a=sum(A/l for l,(A,B,C) in zip(lam,rows))
    b=sum(B/l for l,(A,B,C) in zip(lam,rows))
    m=k+sum(C/l for l,(A,B,C) in zip(lam,rows))
    if m<=0:
        raise ValueError("static off-diagonal must be negative")
    if high_diag is None:
        return a+m,b+m,k
    u,v=map(_f,high_diag)
    if u<=a or v<=b or (u-a)*(v-b)!=m*m:
        raise ValueError("static zero mode failed")
    return u,v,k


def _incidences(paths,p):
    adj=[[] for _ in range(p)]
    for i,e in enumerate(paths):
        adj[e.low].append((i,e.magnitude,e.magnitude))
        if e.high is not None:
            adj[e.high].append((i,e.magnitude,-e.magnitude))
    return adj


def _complete(lam, rows, high, paths):
    out=[]
    for (A,B,C),inc in zip(rows,_incidences(paths,len(lam))):
        if not inc or sum(t for _,_,t in inc)!=C:
            raise ValueError("missing incidence or wrong signed residue")
        slots,q,_=zip(*inc)
        H=sum(q)
        if A*B<H*H or (A*B>H*H and len(q)==1):
            raise ValueError("insufficient per-pole left/right allocation")
        poly=None if A*B==H*H else (B,-(A*B+q[0]*q[0]-(H-q[0])**2),q[0]*q[0]*A)
        out.append(Split(slots,q,A,B,poly))
    return Plan(lam,high,tuple(paths),tuple(out))


def synthesize(poles,reps,*,allow_one=False,high_diag=None,direct=0):
    """Either an exact feasible plan or ValueError; number of paths is free."""
    lam,rows=_read(poles,reps)
    p=len(lam)
    C=[r[2] for r in rows]
    pref=F(0)
    for x in C:
        if not x and pref<=0:
            raise ValueError("zero cross residue at zero cut: no incident path")
        pref+=x
        if pref<0:
            raise ValueError("negative prefix")
    if pref and not allow_one:
        raise ValueError("all two-interior paths require total cross residue zero")
    high=_high(lam,rows,high_diag,direct)
    augmented=C+[(-pref)] if pref else C
    q=deque()
    arcs=[]
    for i,x in enumerate(augmented):
        if x>0:
            q.append([i,x])
        while x<0:
            a,avail=q[0]
            f=min(avail,-x)
            arcs.append([a,i,f])
            x+=f
            if avail==f:
                q.popleft()
            else:
                q[0][1]-=f
    assert not q
    for i,(A,B,Ci) in enumerate(rows):
        if Ci:
            continue
        j=next(k for k,(u,v,_) in enumerate(arcs) if u<i<v)
        u,v,amount=arcs[j]
        cut=min(amount/2,min(A,B)/2)
        arcs[j][2]-=cut
        arcs.extend(([u,i,cut],[i,v,cut]))
    paths=[Path(u,None if v==p else v,x) for u,v,x in arcs]
    marked=set()
    for (A,B,C),inc in zip(rows,_incidences(paths,p)):
        if len(inc)==1 and A*B>inc[0][1]**2:
            marked.add(inc[0][0])
    final=[]
    for i,e in enumerate(paths):
        if i in marked:
            half=Path(e.low,e.high,e.magnitude/2)
            final.extend((half,half))
        else:
            final.append(e)
    assert len(final)<=(2*p if pref else 2*p-2)
    return _complete(lam,rows,high,final)


def fixed_two_three_poles(poles,reps,*,high_diag=None,direct=0):
    """Exactly two paths of two hidden vertices at exactly three distinct poles.

    Returns (number of physical solutions, plan or None). Roots in a nonempty
    plan identify all solutions. Path labels are fixed by singles, not arbitrary.
    """
    lam,rows=_read(poles,reps)
    if len(lam)!=3:
        raise ValueError("exactly three poles required")
    if sum(C for A,B,C in rows):
        return 0,None
    test=[]
    for h in range(3):
        paths=[]
        for i,(A,B,C) in enumerate(rows):
            if i==h:
                continue
            if not C or A*B!=C*C or ((i<h)!=(C>0)):
                break
            paths.append(Path(min(i,h),max(i,h),abs(C)))
        if len(paths)!=2:
            continue
        try:
            plan=_complete(lam,rows,_high(lam,rows,high_diag,direct),paths)
        except ValueError:
            continue
        test.append(plan)
    if not test:
        return 0,None
    assert len(test)==1
    return (2 if any(s.polynomial is not None for s in test[0].splits) else 1), test[0]

"""Quantile tomography for arbitrary finite atomic weights; rational replay.

Depends on A125 random_pilot_tomography.py for the affine contrast plan.
Tables are iterables of (scalar value, weight). Spatial atoms use the same
(value,weight) layout with a tuple as value. All arithmetic is rational.
"""
from collections import defaultdict
from dataclasses import dataclass
from fractions import Fraction as F
from random import Random
from random_pilot_tomography import plan, invert_contrasts, finite_pilots


def pack(table):
    mass=defaultdict(F)
    for x,w in table:
        w=F(w)
        if w<0:
            raise ValueError("negative mass")
        if w:
            mass[x]+=w
    if sum(mass.values())!=1:
        raise ValueError("need a probability table")
    return tuple(sorted(mass.items()))


def scalar_table(table):
    return pack((F(x),F(w)) for x,w in table)


def quantile_zip(tables):
    """Yield common quantile intervals as (mass, tuple of values)."""
    T=[scalar_table(t) for t in tables]
    if not T:
        raise ValueError("need nonempty list of probability tables")
    i=[0]*len(T)
    left=[tab[0][1] for tab in T]
    while i[0]<len(T[0]):
        w=min(left)
        yield w,tuple(tab[j][0] for tab,j in zip(T,i))
        for k in range(len(T)):
            left[k]-=w
            if not left[k]:
                i[k]+=1
                if i[k]<len(T[k]):
                    left[k]=T[k][i[k]][1]
    assert all(j==len(tab) for j,tab in zip(i,T))


def integrate_unit_cells(rows,q):
    """Average a vector-valued quantile step function on q fixed equal cells."""
    if q<1:
        raise ValueError("q positive required")
    out=[]
    left=F(1,q)
    acc=None
    for w,v in rows:
        while w:
            take=min(left,w)
            if acc is None:
                acc=[F(0)]*len(v)
            for j,x in enumerate(v):
                acc[j]+=take*x
            w-=take
            left-=take
            if not left:
                out.append(tuple(q*x for x in acc))
                left=F(1,q)
                acc=None
    if len(out)!=q or acc is not None:
        raise ValueError("quantile path must have length one")
    return tuple(out)


def dot(a,b):
    return sum((x*y for x,y in zip(a,b)),F(0))


@dataclass(frozen=True)
class Result:
    atoms: tuple
    rows: tuple
    reports: tuple
    contrast_plan: object


def recover_from_plan(a,beta,query,*,pivot=0,equal_q=None):
    """One anchor + d-1 positive-biased contrasts.
    
    Leave equal_q=None for unknown weights. If equal_q is supplied,
    assumes q true atoms of mass 1/q (coincidences allowed).
    """
    P=plan(a,beta,pivot)
    rows=(P.anchor,)+P.rows
    reports=tuple(scalar_table(query(r)) for r in rows)
    common=quantile_zip(reports)
    if equal_q is None:
        entries=((invert_contrasts(P,xs[0],xs[1:]),w) for w,xs in common)
    else:
        bands=integrate_unit_cells(common,equal_q)
        entries=((invert_contrasts(P,xs[0],xs[1:]),F(1,equal_q)) for xs in bands)
    return Result(pack(entries),rows,reports,P)


def recover(d,q,query,*,M=None,seed=None,rng=None,pivot=0,equal_weights=False):
    """d queries; failure probability <= q*(q-1)/(2*M) for a fixed input.
    
    Center/weights/minimum point spacing not required. For useful confidence
    pick M above q*(q-1)/2. Without equal_weights the output can exceed q atoms.
    """
    if q<1:
        raise ValueError("q positive required")
    if M is None:
        M=max(2,2*q*(q-1))
    rng=Random(seed) if rng is None else rng
    a=finite_pilots(d,1,M,rng)[0]
    return recover_from_plan(a,4*d*M,query,pivot=pivot,
                             equal_q=q if equal_weights else None)


def checksum_row(rows,weights):
    w=tuple(map(F,weights))
    if not w or len(w)!=len(rows) or min(w)<=0 or sum(w)!=1:
        raise ValueError("need positive convex weights on all sensing rows")
    d=len(rows[0])
    if any(len(a)!=d for a in rows):
        raise ValueError("rows must have common dimension")
    return tuple(sum(t*a[j] for t,a in zip(w,rows)) for j in range(d))


def checksum_deficit(tables,weights,checksum_table):
    """Observed candidate second moment minus observed checksum second moment."""
    w=tuple(map(F,weights))
    if not w or len(w)!=len(tables) or min(w)<=0 or sum(w)!=1:
        raise ValueError("need positive convex weights on all tables")
    second=sum(m*dot(w,z)**2 for m,z in quantile_zip(tables))
    actual=sum(m*x*x for x,m in scalar_table(checksum_table))
    return second-actual


def quantile_validation_bound(deficit,L,anchor_gap,weights,*,anchor=0,
                              noise=F(0),radius=None):
    """W1 bound when actual anchor separates all true atoms.
    
    At positive noise, all true and supplied scalar laws must be supported
    in [-radius,radius] (clip observations first if needed). anchor_gap
    must be a certified true lower bound, not an observed noisy gap.
    """
    w=tuple(map(F,weights))
    L,anchor_gap,noise=map(F,(L,anchor_gap,noise))
    if len(w)<2 or min(w)<=0 or sum(w)!=1 or not 0<=anchor<len(w):
        raise ValueError("positive convex weights on d>=2 rows required")
    if L<=0 or anchor_gap<=0 or noise<0:
        raise ValueError("need positive inverse-norm bound and anchor gap")
    D=F(deficit)
    if noise:
        if radius is None or F(radius)<0:
            raise ValueError("nonnegative radius required at positive noise")
        D+=4*F(radius)*noise
    tiny=min(w[i] for i in range(len(w)) if i!=anchor)
    return len(w)*L*noise + L*max(F(0),D)/(anchor_gap*w[anchor]*tiny)


def checksum_transport_components(deficit,L,weights,*,noise=F(0),
                                  radius=None,weighted_inverse=None):
    """Return exact (a,b) certifying W2 <= sqrt(a)+sqrt(b).
    
    True marginal/weighted-checksum data require finite second moments.
    At positive W2 noise use clipped data and a valid radius R for true
    projections; L is the max-norm inverse bound. Optional weighted_inverse
    bounds ||A^{-1} diag(1/weights)||_{2 -> infinity}.
    """
    w=tuple(map(F,weights))
    L,noise=map(F,(L,noise))
    if not w or min(w)<=0 or sum(w)!=1 or L<=0 or noise<0:
        raise ValueError("need positive convex weights, L>0, noise>=0")
    D=F(deficit)
    if noise:
        if radius is None or F(radius)<0:
            raise ValueError("nonnegative radius required at positive noise")
        D+=4*F(radius)*noise
    T=L/min(w) if weighted_inverse is None else F(weighted_inverse)
    if T<=0:
        raise ValueError("positive weighted inverse bound required")
    return len(w)*L**2*noise**2,2*T**2*max(F(0),D)

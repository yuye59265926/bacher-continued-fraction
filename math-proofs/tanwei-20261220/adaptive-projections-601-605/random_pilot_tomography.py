"""Randomized pilot/contrast recovery of two equal-mass atoms.

Standard-library reference for finite rational one-dimensional replies. A call
query(row) returns [(projected_position, mass), ...]. Output center and
half-gap determine (delta_(center-half_gap)+delta_(center+half_gap))/2.
For fixed unknown input and ANY bounded per-row W_p replies, t randomized
pilots per group with 2M grid values give failure probability at most M**(-t).
Dense direction arrays are used; decoder has no sign search.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from random import Random


def dot(a,b):
    return sum((x*y for x,y in zip(a,b)),F(0))


def norm_inf(xs):
    return max(map(abs,xs),default=F(0))


def quantile_halves(table):
    """Return (center, nonnegative half-gap) from a finite probability law."""
    xs=sorted((F(x),F(w)) for x,w in table)
    if any(w<0 for _,w in xs) or sum(w for _,w in xs)!=1:
        raise ValueError("probability law must have nonnegative unit mass")
    half=F(1,2)
    low=high=F(0)
    for x,w in xs:
        left=min(w,half)
        low+=left*x
        high+=(w-left)*x
        half-=left
    return low+high,high-low


@dataclass(frozen=True)
class Plan:
    anchor: tuple
    signs: tuple
    mass: tuple
    pivot: int
    beta: F
    rows: tuple


def plan(anchor,beta,pivot=0):
    """Arbitrary signed unit-l1 pilot; deterministic contrast plan for it."""
    a=tuple(map(F,anchor))
    d=len(a)
    beta=F(beta)
    if d<2 or not 0<=pivot<d or beta<=0 or sum(map(abs,a))!=1:
        raise ValueError("need d>=2, unit-l1 anchor, beta>0 and valid pivot")
    s=tuple(1 if x>=0 else -1 for x in a)
    w=tuple(map(abs,a))
    rest=[j for j in range(d) if j!=pivot]
    rows=tuple(tuple((beta*a[i]+s[j]*(i==j)-s[pivot]*(i==pivot))/(beta+2)
                     for i in range(d)) for j in rest)
    return Plan(a,s,w,pivot,beta,rows)


def invert_contrasts(p,anchor_value,reading_values):
    """Linear inverse: inputs here are signed values on the plan rows."""
    a=F(anchor_value)
    diffs=[F(0)]*len(p.anchor)
    I=[j for j in range(len(diffs)) if j!=p.pivot]
    vals=tuple(map(F,reading_values))
    if len(vals)!=len(I):
        raise ValueError("one value per contrast row required")
    for j,y in zip(I,vals):
        diffs[j]=(p.beta+2)*y-p.beta*a
    mean=a-dot(p.mass,diffs)
    return tuple(s*(mean+v) for s,v in zip(p.signs,diffs))


def finite_pilots(d,t,M,rng,*,groups=1):
    """t pilots in each of groups balanced coordinate blocks, unit l1."""
    if d<2 or t<1 or M<1 or not 1<=groups<=d:
        raise ValueError("need d>=2, t>=1, M>=1 and 1<=groups<=d")
    out=[]
    for b in range(groups):
        lo,hi=b*d//groups,(b+1)*d//groups
        for _ in range(t):
            nums=[2*rng.randrange(2*M)-(2*M-1) for i in range(lo,hi)]
            scale=sum(map(abs,nums))
            out.append((F(0),)*lo+tuple(F(n,scale) for n in nums)+(F(0),)*(d-hi))
    return tuple(out)


@dataclass(frozen=True)
class Reconstruction:
    center: tuple
    halfgap: tuple
    chosen: int
    plan: Plan
    pilots: tuple
    pilot_reports: tuple

    def atoms(self):
        return tuple(tuple(a+s*b for a,b in zip(self.center,self.halfgap))
                     for s in (-1,1))


def recover_from_pilots(pilots,beta,query,pivot=0):
    """Fixed pilot list upper guarantee applies on its realized good event."""
    aa=tuple(tuple(map(F,a)) for a in pilots)
    if not aa or any(len(a)!=len(aa[0]) or sum(map(abs,a))!=1 for a in aa):
        raise ValueError("need nonempty, same-dimensional unit-l1 pilots")
    reports=tuple(quantile_halves(query(a)) for a in aa)
    i=max(range(len(aa)),key=lambda k:reports[k][1])
    p=plan(aa[i],beta,pivot)
    rest=tuple(quantile_halves(query(a)) for a in p.rows)
    c=invert_contrasts(p,reports[i][0],[x[0] for x in rest])
    v=invert_contrasts(p,reports[i][1],[x[1] for x in rest])
    return Reconstruction(c,v,i,p,aa,reports)


def recover(d,query,*,t=1,M=4,groups=1,seed=None,rng=None,pivot=0):
    """Make groups*t+d-1 probes; factor <=64*ceil(d/groups)*M+10
    except with probability <=M**(-t). With exactly one pilot the sharper
    factor <=32*d*M+10 holds. A fixed seed is for reproducibility only.
    """
    rng=Random(seed) if rng is None else rng
    aa=finite_pilots(d,t,M,rng,groups=groups)
    return recover_from_pilots(aa,4*((d+groups-1)//groups)*M,query,pivot)


def matching_upper(c,v,sol):
    """Max-cost of the better of the two equal-weight matchings (Wp upper)."""
    return min(max(norm_inf(tuple(a+s*b-e-s*f*sg for a,b,e,f in
                                  zip(c,v,sol.center,sol.halfgap)))
                   for s in (-1,1)) for sg in (-1,1))

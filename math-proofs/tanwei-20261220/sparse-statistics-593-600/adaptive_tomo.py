"""A123: stable adaptive scalar tomography of sparse geometric laws.

Exact Fraction arithmetic, standard library. General-q branch: finite
1D L1 quantizers, Cartesian grid, certified projective direction, snap.
Two equal atoms: robust sign blocks, with projections of l1 norm <= 1.
No original-draw recovery or statistical sample claim is made.
"""
from bisect import bisect_left
from collections import defaultdict
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import combinations,product
from random import Random


def dot(a,b):
    return sum((x*y for x,y in zip(a,b)),F(0))


def law1(table):
    out={F(v):F(p) for v,p in table.items() if p}
    if not out or sum(out.values())!=1 or min(out.values())<0:
        raise ValueError("normalized positive 1D weight table required")
    return out


def _pref(values):
    out=[F(0)]
    for a in values:
        out.append(out[-1]+a)
    return out


def quantize_l1(table,q):
    """Exact optimal <=q-atom 1D L1 quantizer of a finite weighted table."""
    law=law1(table)
    x=tuple(sorted(law))
    n=len(x)
    if q<1:
        raise ValueError("q>=1 required")
    if q>=n:
        return x,F(0)
    P=_pref(law[u] for u in x)
    M=_pref(u*law[u] for u in x)

    def segment(i,j):
        k=bisect_left(P,(P[i]+P[j])/2,i+1,j+1)-1
        a=x[k]*(P[k]-P[i])-(M[k]-M[i])
        b=(M[j]-M[k+1])-x[k]*(P[j]-P[k+1])
        return a+b,x[k]

    parts=[[F(0)]+[None]*n]
    choice={}
    for nseg in range(1,q+1):
        cur=[None]*(n+1)
        for j in range(nseg,n+1):
            tally=[(parts[-1][i]+segment(i,j)[0],i)
                   for i in range(nseg-1,j) if parts[-1][i] is not None]
            cur[j],choice[nseg,j]=min(tally)
        parts.append(cur)
    landmarks=[]
    j=n
    for nseg in range(q,0,-1):
        i=choice[nseg,j]
        landmarks.append(segment(i,j)[1])
        j=i
    return tuple(sorted(set(landmarks))),parts[-1][-1]


def grid_from_marginals(tables,q,max_points=100000):
    landmarks=[]
    size=1
    for t in tables:
        g,_=quantize_l1(t,q)
        size*=len(g)
        if size>max_points:
            raise ValueError("Cartesian grid exceeds the requested limit")
        landmarks.append(g)
    if not landmarks:
        raise ValueError("at least one coordinate table required")
    return tuple(product(*landmarks))


def _dist(x,y):
    return max((abs(v-u) for v,u in zip(x,y)),default=F(0))


def grid_probe(grid,rng=None,trials=64):
    """Return (rational probe, certified separation) by checking every pair.

    The candidate grid of random coefficients gives acceptance >=1/2 per
    independent ideal draw; exact deterministic verification is mandatory.
    """
    g=tuple(dict.fromkeys(tuple(map(F,x)) for x in grid))
    if not g or not len(g[0]) or len(set(map(len,g)))!=1:
        raise ValueError("nonempty common-dimensional grid required")
    d=len(g[0])
    if len(g)==1:
        return (F(1),)+(F(0),)*(d-1),F(1)
    rng=Random() if rng is None else rng
    M=len(g)*(len(g)-1)//2
    size=4*M
    threshold=F(1,4*d*M)
    pairs=[(tuple(a-b for a,b in zip(x,y)),_dist(x,y))
           for x,y in combinations(g,2)]
    for i in range(trials):
        direction=tuple(F(2*rng.randrange(size)-(size-1),d*(size-1)) for _ in range(d))
        margin=min(abs(dot(direction,v))/s for v,s in pairs)
        if margin>=threshold:
            return direction,margin
    raise ValueError("no certified probe in the trial budget (retry allowed)")


def snap_restore(last_table,grid,direction):
    """Push last scalar law to nearest projected grid point and invert."""
    order=sorted((dot(direction,v),tuple(v)) for v in grid)
    if not order or len(order)!=len({c for c,v in order}):
        raise ValueError("nonempty grid and injective probe required")
    z=[p for p,v in order]
    result=defaultdict(F)
    for x,w in law1(last_table).items():
        j=bisect_left(z,x)
        options=range(max(0,j-1),min(len(z),j+1))
        best=min(options,key=lambda i:(abs(x-z[i]),i))
        result[order[best][1]]+=w
    return dict(result)


def mean_halves(table):
    """Return centre and half-gap of the conditional means of two halves."""
    law=law1(table)
    low=F(0)
    remaining=F(1,2)
    for x,w in sorted(law.items()):
        t=min(w,remaining)
        low+=t*x
        remaining-=t
        if not remaining:
            break
    c=sum(x*w for x,w in law.items())
    return c,c-2*low


def _greedy(weights,target):
    out=[]
    for p in weights:
        take=(p<=target)
        out.append(take)
        if take:target-=p
    return tuple(out)


def _nearest_subset(weights,target):
    """Nearest subset sum for descending superincreasing weights."""
    tot=sum(weights)
    low=_greedy(weights,target)
    high=tuple(not u for u in _greedy(weights,tot-target))
    score=lambda s:abs(sum(w for w,t in zip(weights,s) if t)-target)
    return min((low,high),key=score)


@dataclass(frozen=True)
class BlockProbe:
    direction: tuple
    scale: F
    coords: tuple
    coefficients: tuple


@dataclass(frozen=True)
class TwoAtomDesign:
    centre: tuple
    magnitudes: tuple
    anchor: int
    probes: tuple

    def decode(self,extra_tables):
        """Exact rational output equal-weight law from the additional tables."""
        if len(extra_tables)!=len(self.probes):
            raise ValueError("one result per block probe required")
        v=list(self.magnitudes)
        for b,R in zip(self.probes,extra_tables):
            _c,raw=mean_halves(R)
            g=b.scale*raw
            w=tuple(a*self.magnitudes[i] for i,a in zip(b.coords,b.coefficients))
            target=(g-self.magnitudes[self.anchor]+sum(w))/2
            flags=_nearest_subset(w,target)
            for i,f in zip(b.coords,flags):
                v[i]=self.magnitudes[i] if f else -self.magnitudes[i]
        lo=tuple(x-u for x,u in zip(self.centre,v))
        hi=tuple(x+u for x,u in zip(self.centre,v))
        return {lo:F(1)} if lo==hi else {lo:F(1,2),hi:F(1,2)}


def two_atom_design(axis_tables,r):
    """d fixed axes, then r<=d-1 chosen scalar probes for two equal atoms."""
    d=len(axis_tables)
    if d<2 or not 1<=r<=d-1:
        raise ValueError("d>=2 and 1<=r<=d-1 required")
    rows=tuple(map(mean_halves,axis_tables))
    c,mag=tuple(x for x,a in rows),tuple(a for x,a in rows)
    anchor=max(range(d),key=mag.__getitem__)
    ids=tuple(i for i in range(d) if i!=anchor)
    probes=[]
    base,tail=divmod(d-1,r)
    i=0
    for j in range(r):
        L=base+(j<tail)
        block=tuple(sorted(ids[i:i+L],key=mag.__getitem__,reverse=True))
        alpha=tuple(F(1,2**(k+2)) for k in range(L))
        z=[F(0)]*d
        z[anchor]=F(1)
        for k,a in zip(block,alpha):
            z[k]=a
        s=sum(z)
        probes.append(BlockProbe(tuple(a/s for a in z),s,block,alpha))
        i+=L
    return TwoAtomDesign(c,mag,anchor,tuple(probes))


def project(law,direction):
    out=defaultdict(F)
    for v,p in law.items():
        out[dot(v,direction)]+=p
    return dict(out)

"""A279. Ambient E-optimality by adding bridges to a fixed simple core.

Universal proof: moment polytope ball of radius 1/162. Constructive
sufficient bound: denominator >=326*ceil(sqrt(nonzero features)).
The exact core law compiler enumerates anchored core sign states, not
the bridge states; its default core bit limit prevents accidental blowup.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from math import isqrt, lcm
from itertools import combinations


def _root(a):
    x=isqrt(a)
    return x+int(x*x!=a)


def _walsh(a):
    b=list(a)
    h=1
    while h<len(b):
        for i in range(0,len(b),2*h):
            for j in range(i,i+h):
                x,y=b[j],b[j+h]
                b[j],b[j+h]=x+y,x-y
        h*=2
    return b


@dataclass(frozen=True)
class Core:
    n: int
    edges: tuple
    free: tuple
    masks: tuple
    pairs: tuple

    @property
    def triangles(self):
        return bool(set(self.masks)&set(self.pairs))

    def targets(self,t):
        """Return (central size, L, feature coefficient numerators)."""
        k=len(self.edges)
        m=k+t
        if t<0 or m<2:
            raise ValueError("require nonnegative extra bridge count and m>=2")
        if m%2==0 and self.triangles:
            raise ValueError("even total with a triangle: impossible")
        a=-1 if m&1 else 0
        L=m if m&1 else m-1
        e={x:a for x in self.masks}
        e.update((x,-1) for x in self.pairs)
        return (m+1)//2,L,e

    def bound(self,t):
        """(nonzero feature count, existential sufficient, constructive sufficient)."""
        r,L,e=self.targets(t)
        D=sum(val!=0 for val in e.values())
        lift=t>=len(self.edges)
        return D,lift and L*L>=162*162*D,lift and L>=326*_root(D)


def make_core(n,edges):
    E=tuple(tuple(sorted(z)) for z in edges)
    if (n<1 or len(set(E))!=len(E) or
         any(len(z)!=2 or not(0<=z[0]<z[1]<n) for z in E)):
        raise ValueError("require a simple graph on labels 0..n-1")
    p=list(range(n))
    def root(x):
        while x!=p[x]:
            p[x]=p[p[x]]
            x=p[x]
        return x
    for a,b in E:
        x,y=root(a),root(b)
        p[max(x,y)]=min(x,y)
    free=tuple(i for i in range(n) if root(i)!=i)
    bit={x:1<<i for i,x in enumerate(free)}
    masks=tuple(bit.get(a,0)^bit.get(b,0) for a,b in E)
    pairs=tuple(sorted({x^y for x,y in combinations(masks,2)}))
    assert len(masks)==len(set(masks)) and 0 not in masks and 0 not in pairs
    return Core(n,E,free,masks,pairs)


@dataclass(frozen=True)
class BridgeLaw:
    core: Core
    extra: int
    r: int
    masses: tuple

    def verify(self):
        try:
            r,L,e=self.core.targets(self.extra)
        except ValueError:
            return False
        if r!=self.r or len(self.masses)!=1<<len(self.core.free):
            return False
        if sum(self.masses)!=1 or min(self.masses)<0:
            return False
        W=_walsh(self.masses)
        if any(L*W[x]!=a for x,a in e.items()):
            return False
        for S,p in enumerate(self.masses):
            if p:
                j=sum((x&S).bit_count()&1 for x in self.core.masks)
                if not 0<=self.r-j<=self.extra:
                    return False
        return True

    def sample_edges(self,rng):
        """Core edge indices, then sampled bridges with consecutive indices."""
        d=lcm(*(p.denominator for p in self.masses))
        x=rng.randrange(d)
        for S,p in enumerate(self.masses):
            q=int(p*d)
            if x<q:
                A=tuple(i for i,w in enumerate(self.core.masks) if (w&S).bit_count()&1)
                k=len(self.core.edges)
                return A+tuple(k+j for j in rng.sample(range(self.extra),self.r-len(A)))
            x-=q
        raise AssertionError("invalid mass law")


def _iterate(theta,keys,U,fast=True):
    """Exact bounded-density correction when ||theta||_2 <= U <= 1/326."""
    assert 0<=U<=F(1,326) and sum(theta[x]**2 for x in keys)<=U*U
    n=len(theta)
    f=_walsh(theta)
    if fast and min(f)>=-1:
        return tuple((1+y)/n for y in f)
    w=[F(1)]*n
    gap=1-325*U
    B=_root(len(keys))
    while B*U>gap:
        a=162*U
        g=[max(y,-a) for y in f]
        z=sum(g)/n
        w=[x+y-z for x,y in zip(w,g)]
        G=_walsh(g)
        for x in keys:
            theta[x]-=G[x]/n
        f=_walsh(theta)
        U/=2
    S=tuple((x+y)/n for x,y in zip(w,f))
    assert min(S)>=0 and sum(S)==1
    return S


def certify(core,t,max_free=17):
    """Rational core law if easy Fourier density or guaranteed iteration applies.

    The input theorem assumes the t extra edges are genuinely bridges in the
    full graph and t>=k. Arithmetic certificates never infer topology from t.
    Return None on an uncertified denominator, not a nonexistence result.
    """
    r,L,e=core.targets(t)
    k=len(core.edges)
    if t<k:
        raise ValueError("implementation requires t>=number of core edges")
    u=len(core.free)
    if u>max_free:
        raise ValueError("core table too large")
    size=1<<u
    T=[F(0)]*size
    for j,v in e.items():
        T[j]=F(v,L)
    U=F(_root(sum(v!=0 for v in e.values())),L)
    if U<=F(1,326):
        W=_iterate(T,tuple(e),U)
    else:
        poly=_walsh(T)
        if min(poly)<-1:
            return None
        W=tuple((1+x)/size for x in poly)
    cert=BridgeLaw(core,t,r,W)
    assert cert.verify()
    return cert

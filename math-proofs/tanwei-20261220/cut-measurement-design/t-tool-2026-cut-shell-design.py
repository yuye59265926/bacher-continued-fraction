"""A273. Exact E-optimal designs for raw undirected cut-sum measurements.

There are n labeled vertices and all unordered edge weights are coordinates.
Factor normalization: a cut row is 1 on crossing edges and 0 elsewhere; a
design is a probability law. The output is an approximate design, not a
small fixed-cardinality sampling guarantee.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import combinations
from math import comb


def modes(n,k):
    """Eigenvalues (constant, vertex-additive, degree-zero) for a uniform k-cut."""
    if not isinstance(n,int) or n<4 or not isinstance(k,int) or not 0<=k<=n:
        raise ValueError("require n>=4 and 0<=k<=n")
    r=k*(n-k)
    return (F(r*r,comb(n,2)),F((n-2*k)**2*r,n*(n-1)*(n-2)),
        F(4*r*(k-1)*(n-k-1),n*(n-1)*(n-2)*(n-3)))


@dataclass(frozen=True)
class Design:
    n: int
    shells: tuple      # (size, probability), size canonical <= n/2
    value: F
    weight_additive: F # dual upper certificate, complementary weight residual
    both_bottlenecks: bool

    @property
    def spectrum(self):
        return tuple(sum(w*modes(self.n,k)[j] for k,w in self.shells) for j in range(3))


def optimal_design(n,allowed=None):
    """Over arbitrary cut distributions with sizes in allowed."""
    if not isinstance(n,int) or n<4:
        raise ValueError("n must be at least 4")
    sizes=tuple(range(1,n//2+1)) if allowed is None else tuple(allowed)
    if not sizes or any(not isinstance(k,int) or not 0<=k<=n for k in sizes):
        raise ValueError("invalid allowed size menu")
    K=sorted({min(k,n-k) for k in sizes if 0<k<n})
    if not K:
        return Design(n,((0,F(1)),),F(0),F(1),False)
    zs=sorted(((n-2*k)**2,k) for k in K)
    z0=n-2
    L=[(z,k) for z,k in zs if z<=z0]
    R=[(z,k) for z,k in zs if z>=z0]
    if not L:
        z,k=R[0]
        return Design(n,((k,F(1)),),modes(n,k)[2],F(0),False)
    if not R:
        z,k=L[-1]
        return Design(n,((k,F(1)),),modes(n,k)[1],F(1),False)
    l,k0=L[-1]
    r,k1=R[0]
    center=F(l+r,2)
    a=n*n-2*center
    b=n*n+(n-2)**2-2*center
    eta=b/(b+(n-3)*a)
    if l==r:
        return Design(n,((k0,F(1)),),modes(n,k0)[1],eta,True)
    _,A,B=modes(n,k0)
    _,C,D=modes(n,k1)
    p=(C-D)/(C-D+B-A)
    return Design(n,((k0,p),(k1,1-p)),p*A+(1-p)*C,eta,True)


def expected_sign_moments(design):
    """Same degree-2/4 target moments (exchangeable; constant per degree)."""
    n=design.n
    def one(k,r):
        return F(sum((-1)**j*comb(r,j)*comb(n-r,k-j)
               for j in range(r+1) if 0<=k-j<=n-r),comb(n,k))
    return tuple(sum(p*one(k,r) for k,p in design.shells) for r in (2,4))


def _subsets(n,data):
    out=[]
    for S,p in data:
        S=frozenset(S)
        p=F(p)
        if p<0 or any(not isinstance(v,int) or not 0<=v<n for v in S):
            raise ValueError("invalid cut distribution")
        if p:
            out.append((S,p))
    if sum(p for S,p in out)!=1:
        raise ValueError("probabilities must sum to 1")
    return tuple(out)


def moment_certificate(design,distribution):
    """Verify exact size probabilities and the target 2-/4-sign moments.

    True implies the same Gram. With an active crossover it is also necessary
    for optimality in the given allowed size class (up to cut complements).
    """
    n=design.n
    D=_subsets(n,distribution)
    weights={}
    for S,p in D:
        k=min(len(S),n-len(S))
        weights[k]=weights.get(k,F(0))+p
    if weights!=dict(design.shells):
        return False
    for degree,v in zip((2,4),expected_sign_moments(design)):
        for ids in combinations(range(n),degree):
            x=set(ids)
            if sum(p*(-1)**len(S&x) for S,p in D)!=v:
                return False
    return True


def components(n,rhs):
    """Three orthogonal edge-space components, lexicographic (i,j), i<j."""
    e=tuple(combinations(range(n),2))
    h=tuple(map(F,rhs))
    if n<4 or len(h)!=len(e):
        raise ValueError("bad vertex count or rhs dimension")
    deg=[F(0)]*n
    for (i,j),x in zip(e,h):
        deg[i]+=x
        deg[j]+=x
    c=sum(h)/len(e)
    a=[(x-(n-1)*c)/(n-2) for x in deg]
    return (tuple(c for _ in e),tuple(a[i]+a[j] for i,j in e),
            tuple(x-c-a[i]-a[j] for (i,j),x in zip(e,h)))


def invert_gram(n,rhs,spectrum):
    """Inverse of a nonsingular symmetric Gram, not a general observed matrix."""
    s=tuple(map(F,spectrum))
    if len(s)!=3 or min(s)<=0:
        raise ValueError("positive Gram spectrum required")
    C=components(n,rhs)
    return tuple(sum(x/a for x,a in zip(col,s)) for col in zip(*C))


def recover(design,observations,verify=True):
    """Exact weighted least squares when the actual quadrature has design Gram.

    observations: tuples (cut as iterable, probability mass, observed sum).
    If verify=False, caller must already know the weighted Gram equality.
    """
    n=design.n
    obs=tuple((frozenset(S),F(p),F(y)) for S,p,y in observations)
    D=tuple((S,p) for S,p,y in obs)
    _subsets(n,D)
    if verify and not moment_certificate(design,D):
        raise ValueError("observation law not certified for target moments")
    rhs=[sum(p*y for S,p,y in obs if (i in S)!=(j in S))
         for i,j in combinations(range(n),2)]
    return invert_gram(n,rhs,design.spectrum)


def balanced_repair(n):
    """n-1 exact additional cuts after a full balanced shell, n even >=4."""
    if n<4 or n%2:
        raise ValueError("requires even n>=4")
    k=n//2-1
    B=set(range(k))
    U=set(range(k,n))
    a,b=0,k
    # Double-star spanning tree in the bipartite swap graph; skip one leaf.
    omit=n-1
    swaps=[(a,y) for y in sorted(U) if y!=omit]
    swaps.extend((x,b) for x in sorted(B) if x!=a)
    return (tuple(sorted(B)),)+tuple(tuple(sorted(B-{x}|{y})) for x,y in swaps)

"""A325: exact Bernstein deficits and local inverse-heat/factorial symbols.
Python 3.10+ standard library. Polynomial dict maps exponent tuples to rationals.
The caller supplies the zero set and positivity conditions of #802.
"""
from fractions import Fraction as F
from math import comb, factorial, prod, ceil


def indices(d,N):
    """d-tuples of nonnegative integers with sum<=N."""
    if d==0:
        yield ()
    else:
        for i in range(N+1):
            for a in indices(d-1,N-i):
                yield (i,)+a


def normalize(P):
    if not P:
        return {}
    d=len(next(iter(P)))
    if any(len(a)!=d or any(not isinstance(j,int) or j<0 for j in a) for a in P):
        raise ValueError("bad polynomial exponents")
    return {tuple(a):F(c) for a,c in P.items() if c}


def fall(n,j):
    return prod(range(n-j+1,n+1)) if j<=n else 0


def grade(P,j):
    return {a:c for a,c in P.items() if sum(a)==j and c}


def evaluate(P,x):
    return sum((c*prod(F(t)**j for t,j in zip(x,a)) for a,c in P.items()),F(0))


def shift(P,z):
    """Return P(z+x), e.g. for taking the first Taylor homogeneous form."""
    Q={}
    for a,c in normalize(P).items():
        if len(z)!=len(a):
            raise ValueError("wrong dimension")
        for b in indices(len(a),sum(a)):
            if any(v>w for v,w in zip(b,a)):
                continue
            q=c*prod(comb(w,v)*F(u)**(w-v) for u,v,w in zip(z,b,a))
            Q[b]=Q.get(b,F(0))+q
    return normalize(Q)


def bernstein_coeff(P,N,alpha):
    """Barycentric Bernstein coefficient with first d counts alpha, rest N-sum."""
    if N<0 or any(i<0 for i in alpha) or sum(alpha)>N:
        raise ValueError("invalid lattice node")
    terms=normalize(P)
    if any(sum(a)>N or len(a)!=len(alpha) for a in terms):
        raise ValueError("polynomial degree/dimension exceeds basis")
    return sum((c*F(prod(fall(i,j) for i,j in zip(alpha,a)),fall(N,sum(a)))
                for a,c in terms.items()),F(0))


def min_bernstein(P,N):
    """Exact exhaustive minimum and an attaining node; polynomial dict nonempty."""
    P=normalize(P)
    if not P or N<max(map(sum,P)):
        raise ValueError("need a nonzero polynomial and valid degree")
    d=len(next(iter(P)))
    terms=[(a,c/fall(N,sum(a))) for a,c in P.items()]
    J=max(j for a in P for j in a)
    cache=[[fall(i,j) for j in range(J+1)] for i in range(N+1)]
    def value(b):
        return sum((c*prod(cache[i][j] for i,j in zip(b,a)) for a,c in terms),F(0))
    return min((value(b),b) for b in indices(d,N))


def certificate_degree(P,epsilon,cap=4096):
    """Exact smallest N for all Bernstein coefficients >=0 of P+epsilon.
    Returns None if cap too small. Assumes epsilon positive and P nonzero.
    """
    P=normalize(P)
    N=max(map(sum,P))
    eps=F(epsilon)
    if eps<=0:
        raise ValueError("epsilon must be positive")
    if cap<N:
        return None
    if min_bernstein(P,N)[0]>=-eps:
        return N
    lo=N
    hi=min(cap,max(N+1,2*N))
    while min_bernstein(P,hi)[0]<-eps:
        if hi==cap:
            return None
        lo,hi=hi,min(cap,2*hi)
    while hi-lo>1:
        m=(lo+hi)//2
        if min_bernstein(P,m)[0]>=-eps:
            hi=m
        else:
            lo=m
    return hi


def laplace_cov(P,cov):
    d=len(cov)
    Q={}
    for a,c in P.items():
        for i in range(d):
            for j in range(d):
                x=a[i]*(a[j]-int(i==j))
                if x:
                    b=list(a)
                    b[i]-=1
                    b[j]-=1
                    b=tuple(b)
                    Q[b]=Q.get(b,F(0))+cov[i][j]*x*c
    return normalize(Q)


def interior_symbol(P,z):
    """Q=e^{-Sigma(z):Hess/2}P. P is given in local variables."""
    z=tuple(map(F,z))
    if min(z)<=0 or sum(z)>=1:
        raise ValueError("need relative interior")
    cov=tuple(tuple(x*int(i==j)-x*y for j,y in enumerate(z)) for i,x in enumerate(z))
    T=normalize(P)
    Q=T.copy()
    k=0
    while T:
        k+=1
        T={a:-c/(2*k) for a,c in laplace_cov(T,cov).items()}
        for a,c in T.items():
            Q[a]=Q.get(a,F(0))+c
    return normalize(Q)


def vertex_defect(local,margin):
    """Vertex profile, using P_k(u)>=margin*(sum u)^k on u>=0.
    Supplied lower bound must be justified (not verified here). Return
    (leading negative exponent or None, its absolute constant, witness, cutoff).
    Dict local uses coordinates whose common zero is the vertex.
    """
    P=normalize(local)
    if not P:
        raise ValueError("nonzero polynomial required")
    m=F(margin)
    if m<=0:
        raise ValueError("positive leading-form margin required")
    orders=sorted({sum(a) for a in P})
    if orders[0]<1:
        raise ValueError("zero required")
    lead=grade(P,orders[0])
    A=sum(abs(c)*(prod(factorial(j) for j in a)-1) for a,c in lead.items())
    R=max(1,ceil(A/m))
    D={j:grade(P,j) for j in orders}
    winner=None
    for alpha in indices(len(next(iter(P))),R):
        for j in orders:
            b=sum((c*prod(fall(i,v) for i,v in zip(alpha,a)) for a,c in D[j].items()),F(0))
            if b:
                if b<0:
                    item=(j,b,alpha)
                    if winner is None or item<winner:
                        winner=item
                break
    return (None,F(0),None,R) if winner is None else (winner[0],-winner[1],winner[2],R)

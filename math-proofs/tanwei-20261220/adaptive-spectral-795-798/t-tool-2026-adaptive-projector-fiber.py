"""A319: finite-fiber probes for real orthogonal projections (Python 3.10+).
Separators use Fraction only. center_certificate and affine_fiber_certificate
add SymPy (author checked 1.14.0). Normalized rank-one update is vv.T/(v.Tv).
This is not a general exact algebraic solver or a fast large-n implementation.
"""
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from math import isqrt


def rayleigh(X, v):
    """Exact rational Rayleigh score; v is nonzero and need not be of norm 1."""
    n = len(v)
    return sum(F(v[i])*F(X[i][j])*F(v[j]) for i in range(n) for j in range(n)) / sum(F(t)**2 for t in v)


def exponents(n):
    """Distinct exponents for unordered pairs including double indices."""
    if n < 2:
        raise ValueError("n must be at least 2")
    return tuple(2*n*n*i+i*i for i in range(n))


def separator(matrices, best=False):
    """Separate a known finite list of distinct symmetric rational matrices.
    Returns (integer probe, squared min normalized secant response).
    best=True scans the certified grid for its best uniform margin;
    best=False accepts the first strict separator, possibly with tiny margin.
    Empty candidate lists and malformed shapes rejected.
    """
    A = tuple(tuple(tuple(map(F,row)) for row in X) for X in matrices)
    if not A:
        raise ValueError("empty candidate list")
    n = len(A[0])
    if any(len(X)!=n or any(len(row)!=n for row in X) or
           any(X[i][j]!=X[j][i] for i in range(n) for j in range(i)) for X in A):
        raise ValueError("symmetric matrices of a common size required")
    e = exponents(n)
    if len(A)==1:
        return (1,)+(0,)*(n-1), F(1)  # vacuous margin
    dist = [sum((X[i][j]-Y[i][j])**2 for i in range(n) for j in range(n))
            for X,Y in combinations(A,2)]
    if any(v==0 for v in dist):
        raise ValueError("remove duplicate candidates")
    K = len(dist)
    D = 2*e[-1]
    answer, value = None, F(0)
    for t in range(D*K+1):
        v = tuple(t**j for j in e)
        f = [rayleigh(X,v) for X in A]
        score = min((a-b)**2/r for (a,b),r in zip(combinations(f,2),dist))
        if score>value:
            answer,value=v,score
            if not best:
                break
    if answer is None:
        raise AssertionError("finite menu failed")
    return answer,value


def grid_margin(n, candidates):
    """Guaranteed (very conservative) min (absolute response / Frobenius)."""
    if candidates<2:
        return F(1)
    D=2*exponents(n)[-1]
    J=D*(candidates*(candidates-1)//2)+1
    return F(1, n*n*(D+1)*J**(2*D))


def outer(x):
    return tuple(tuple(F(a)*F(b) for b in x) for a in x)


def rational_rank_one_fiber_diagonal(y):
    """Exact rank-one fiber for the first n-1 coordinate probes ONLY,
    with rational square roots for all n derived weights. No approximation.
    """
    q=tuple(map(F,y))
    q=q+(1-sum(q),)
    if any(v<0 for v in q):
        return ()
    x=tuple(F(isqrt(a.numerator),isqrt(a.denominator)) for a in q)
    if any(u*u!=v for u,v in zip(x,q)):
        raise ValueError("non-rational square roots: outside this exact routine")
    S=[i for i,b in enumerate(x) if b]
    out=[]
    for signs in product((1,-1),repeat=len(S)-1):
        z=list(x)
        for i,s in zip(S[1:],signs):
            z[i]*=s
        out.append(outer(z))
    return tuple(out)


def _setup(n,k,V):
    import sympy as s
    if not 0 < k < n:
        raise ValueError("requires 0<k<n")
    V=tuple(tuple(map(F,v)) for v in V)
    if len(V)!=k*(n-k) or any(len(v)!=n or not any(v) for v in V):
        raise ValueError("expected d=k(n-k) nonzero n-dimensional directions")
    ij=list(combinations_with_replacement(range(n),2))
    rows=[]
    for v in V:
        den=sum(t*t for t in v)
        rows.append([s.Rational(v[i]*v[j]*(1+(i!=j))/den) for i,j in ij])
    L=s.Matrix(rows)
    piv=L.rref()[1]
    if len(piv)!=len(V):
        raise ValueError("dependent first-stage probes")
    free=tuple(i for i in range(len(ij)) if i not in piv)
    z=s.symbols('z:'+str(len(free)))
    def matrix(y):
        x=[None]*len(ij)
        for i,f in zip(free,z):
            x[i]=f
        xs=L[:,piv].inv()*(s.Matrix(y)-L[:,free]*s.Matrix(z))
        for i,f in zip(piv,xs):
            x[i]=f
        X=s.zeros(n)
        for (i,j),t in zip(ij,x):
            X[i,j]=X[j,i]=t
        return X
    return z,matrix


def _minors(X,r):
    # All (r+1)-minors; only needed when square-zero alone permits higher rank.
    n=X.rows
    W=tuple(combinations(range(n),r+1))
    return [X.extract(I,J).det() for m,I in enumerate(W) for J in W[m:]]


def _gb_summary(equations,z):
    import sympy as s
    G=s.groebner(equations,*z,order='grevlex',domain=s.QQ)
    if G.contains(s.Integer(1)):
        return {'kind':'empty','powers':(), 'standard_monomials':0}
    lm=tuple(p.LM(order=G.order).exponents for p in G.polys)
    powers=tuple(min((a[j] for a in lm if a[j] and sum(a)==a[j]),default=0)
                 for j in range(len(z)))
    if not all(powers):
        return {'kind':'positive_dimensional','powers':powers,'standard_monomials':None}
    length=sum(not any(all(a<=b for a,b in zip(g,h)) for g in lm)
               for h in product(*(range(p) for p in powers)))
    return {'kind':'zero_dimensional','powers':powers,'standard_monomials':length}


def center_certificate(n,k,V):
    """Certificate check for sufficiency of d rational fixed probes.
    'zero_dimensional' means the homogeneous scheme is supported at zero.
    A failing certificate does NOT imply a positive-dimensional real fiber.
    """
    import sympy as s
    z,X=_setup(n,k,V)
    B=X([0]*len(V))
    eq=list(B*B)+[s.trace(B)]
    r=min(k,n-k)
    if r<n//2:
        eq+=_minors(B,r)
    return _gb_summary(eq,z)


def affine_fiber_certificate(n,k,V,y):
    """Algebraic length over C at rational data (including multiplicities).
    May include non-real points. Does not list projectors or solve for roots.
    """
    import sympy as s
    z,X=_setup(n,k,V)
    B=X(tuple(s.Rational(F(v)) for v in y))
    eq=list(B*B-B)+[s.trace(B)-k]
    return _gb_summary(eq,z)

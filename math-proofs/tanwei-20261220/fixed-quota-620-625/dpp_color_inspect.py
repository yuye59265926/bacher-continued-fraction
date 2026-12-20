"""A143: exact real-rational DPP Palm and color-count ledger.

A Hermitian contraction, possibly already fugacity tilted, is a premise.
The Gaussian ratio interface supplies parameters, not a finite-size certificate
unless the local-limit error is bounded separately.
"""
from fractions import Fraction as F


def _square(A):
    M=[list(map(F,row)) for row in A]
    if not M or any(len(row)!=len(M) for row in M):
        raise ValueError("expected a nonempty square matrix")
    return M


def det(A):
    M=[list(map(F,row)) for row in A]
    if not M:
        return F(1)
    n=len(M)
    if any(len(row)!=n for row in M):
        raise ValueError("expected square matrix")
    d=F(1)
    for j in range(n):
        i=next((i for i in range(j,n) if M[i][j]),None)
        if i is None:
            return F(0)
        if i!=j:
            M[i],M[j]=M[j],M[i]
            d=-d
        a=M[j][j]
        d*=a
        for i in range(j+1,n):
            c=M[i][j]/a
            if c:
                for k in range(j+1,n):
                    M[i][k]-=c*M[j][k]
                M[i][j]=F(0)
    return d


def palm_pattern(kernel,pattern):
    """Return embedded conditional kernel, pattern probability, squared norms.

    pattern: iterable of (index, 0 or 1), each index only once. Palm update is
    on the original ground set: recorded bits are frozen, not deleted.
    Each squared norm is the exact squared trace norm of its rank-two update.
    """
    K=_square(kernel)
    n=len(K)
    if any(K[i][j]!=K[j][i] for i in range(n) for j in range(n)):
        raise ValueError("this standard-library implementation is real symmetric")
    seen=set()
    P=F(1); ledger=[]
    for i,bit in pattern:
        if i in seen or not 0<=i<n or bit not in (0,1):
            raise ValueError("invalid or duplicate status query")
        seen.add(i)
        v=[K[j][i] if bit else F(j==i)-K[j][i] for j in range(n)]
        p=v[i]
        if p<=0 or p>1:
            raise ValueError("impossible condition or invalid contraction")
        P*=p
        z=sum(t*t for t in v)/p
        ledger.append((p,(1+z)**2-4*p))
        for j,w in enumerate(v):
            for k,u in enumerate(v):
                K[j][k]+=(1 if bit else -1)*(F(j==i and k==i)-w*u/p)
    return tuple(map(tuple,K)),P,tuple(ledger)


def color_stats(kernel,colors):
    """Exact mean and covariance; colors are disjoint index lists."""
    K=_square(kernel)
    n=len(K)
    C=[tuple(x) for x in colors]
    indices=[x for row in C for x in row]
    if not C or len(set(indices))!=len(indices) or any(not 0<=i<n for i in indices):
        raise ValueError("need disjoint index colors")
    mu=tuple(sum(K[i][i] for i in A) for A in C)
    V=tuple(tuple((mu[i] if i==j else F(0))-sum(K[u][v]*K[v][u] for u in A for v in B)
                  for j,B in enumerate(C)) for i,A in enumerate(C))
    return mu,V


def gaussian_parameters(kernel,colors,counts,pattern):
    """Probability of pattern, determinant ratio, and two quadratic exponents.

    Gaussian approximation to local Bayes ratio:
    sqrt(det_ratio)*exp(original_exponent - pattern_exponent).
    Exponents are nonnegative under the positive-definite covariance premise.
    """
    C=[tuple(c) for c in colors]
    K,P,ledger=palm_pattern(kernel,pattern)
    u,V=color_stats(kernel,C)
    v,W=color_stats(K,C)
    y=list(map(F,counts))
    if len(y)!=len(u):
        raise ValueError("count dimensions differ")
    A=det(V); B=det(W)
    if A<=0 or B<=0:
        raise ValueError("need positive-definite covariances")
    def half_quad(M,mean,d0):
        n=len(mean)
        z=[t-m for t,m in zip(y,mean)]
        # Schur block determinant: det([[M,z],[z^T,0]])=-det(M)*quad.
        ext=[list(row)+[zz] for row,zz in zip(M,z)]+[z+[F(0)]]
        return -det(ext)/(2*d0)
    return P,A/B,half_quad(V,u,A),half_quad(W,v,B),ledger

"""Exact trial brackets for depth-two CAT(0) tree topology (TV #896/A419).

Example:
    python t-tool-2026-star-of-bouquets-simplex.py 241/125 192 2 3 5
Only Python stdlib. Results bound max_h sum F_i(q,h), not an extension
constant for fixed edge lengths. Runtime O(k M^2) integer DP transitions.
"""
from fractions import Fraction as Q
from math import isqrt


def z_bounds(u, q, bits=40):
    u, q = Q(u), Q(q)
    if not 0 < u < q:
        raise ValueError("need 0<U<q")
    if bits < 1:
        raise ValueError("bits must be positive")
    y = 1 - u/q
    scale = 1 << bits
    n = isqrt(y.numerator * scale**2 // y.denominator)
    lo = Q(n, scale)
    return lo, (lo if lo**2 == y else Q(n+1, scale))


def minimized_cost(u, q, h, z):
    """Exact rational min over 0<=a/t<=1 at supplied sqrt ratio z."""
    a = q*(1-z)
    b = q*(1-z)**2 + u*(1-h)
    x = min(Q(1), a/b) if b else Q(0)
    return q-2*a*x+b*x*x


def floor_q(x):
    return x.numerator // x.denominator


def ceil_q(x):
    return -floor_q(-x)


def weight_tables(ns, q, M, bits=40):
    ns, q = tuple(ns), Q(q)
    if len(ns) < 2 or any(type(n) is not int or n < 2 for n in ns):
        raise ValueError("need k>=2 groups, each integer n_i>=2")
    if type(M) is not int or M<1:
        raise ValueError("grid M must be positive integer")
    scale = 1 << bits
    lower, upper = [], []
    for n in ns:
        u = Q(2*(n-1), n)
        zm, zp = z_bounds(u,q,bits)
        if q*(1+zm) <= 2:
            raise ValueError("trial/precision does not certify q>1+max(delta_i)")
        lo, hi = [0], [0]
        for j in range(1,M+1):
            h = Q(j,M)
            dm = minimized_cost(u,q,h,zm)-1+2*h
            dp = minimized_cost(u,q,h,zp)-1+2*h
            if not 0 < dm <= dp:
                raise ArithmeticError("nonpositive or reversed denominator interval")
            lo.append(floor_q(scale*h/dp))
            hi.append(ceil_q(scale*h/dm))
        # Also assert exact implementation matches the mathematical monotonicity.
        assert all(a<=b for V in [lo,hi] for a,b in zip(V,V[1:]))
        lower.append(lo); upper.append(hi)
    return lower, upper, scale


def integer_max(tables, budget, zero=(), minimum=()):
    """Integer separable max, sum<=budget, with rationally specified face tests.

    minimum is a tuple of (coordinate, smallest integer count); zero is
    a tuple of coordinates fixed to zero. Returns value, maximizing grid tuple.
    Upper-quantized unconstrained grids are covers, not physical witnesses.
    """
    k = len(tables); M = len(tables[0])-1
    zero = set(zero); minimum = dict(minimum)
    if any(i<0 or i>=k for i in zero|minimum.keys()):
        raise ValueError("invalid coordinate")
    if any(j<0 or j>M or (i in zero and j) for i,j in minimum.items()):
        raise ValueError("invalid minimum")
    v = [None]*(budget+1); v[0]=0
    hist = []
    for i, row in enumerate(tables):
        w = [None]*(budget+1); at = [None]*(budget+1)
        jmin = minimum.get(i,0)
        jmax = 0 if i in zero else M
        for l,val in enumerate(v):
            if val is None:
                continue
            for j in range(jmin,min(jmax,budget-l)+1):
                z = val+row[j]
                if w[l+j] is None or z > w[l+j]:
                    w[l+j],at[l+j] = z,j
        hist.append(at); v=w
    finals = [(v[i],i) for i in range(budget+1) if v[i] is not None]
    if not finals:
        raise ValueError("empty integer domain")
    value, t = max(finals)
    reverse = []
    for at in reversed(hist):
        j=at[t]; reverse.append(j); t-=j
    return value, tuple(reversed(reverse))


def trial(ns, q, M, bits=40, test_faces=False):
    """Certified exact rational lower/upper of the full simplex maximum.

    test_faces also bounds above each face h_i=0 and each region h_i>=1/2,
    lists labelled by i. Neither restriction is assumed in the full bracket.
    """
    ns=tuple(ns)
    lo,hi,s=weight_tables(ns,q,M,bits)
    l, grid = integer_max(lo,M)
    assert sum(grid)==M  # monotone, ties resolved at maximal total
    m=M+len(ns)-1
    v,_=integer_max(hi,m)
    r = {"lower":Q(l,s),"upper":Q(v,s),"lower_grid":grid}
    if test_faces:
        r["zero_upper"] = tuple(
            Q(integer_max(hi,m,zero=(i,))[0],s) for i in range(len(ns)))
        r["half_upper"] = tuple(
            Q(integer_max(hi,m,minimum=((i,(M+1)//2),))[0],s)
            for i in range(len(ns)))
    return r


def formal_homogeneous_arms(ns, a, L, T, g):
    """Q exact trace ratio and centroid squares for within-hub equal arms.

    'Formal' unless the returned centroid squared-distance matrix is
    Euclidean; then equality equals a true finite Euclidean stress ratio.
    """
    a,L,T,g = (tuple(map(Q,x)) for x in (a,L,T,g))
    U = tuple(Q(2*(n-1),n) for n in ns)
    k=len(U)
    if any(len(x)!=k or any(t<=0 for t in x) for x in (a,L,T,g)):
        raise ValueError("positive values, one per group")
    s=tuple(t*v/(t+v) for t,v in zip(T,g)); S=sum(s)
    t=tuple(x+y for x,y in zip(a,L))
    C=tuple(tuple((t[i]+t[j])**2-U[i]*a[i]**2-U[j]*a[j]**2
                  if i!=j else Q(0) for j in range(k)) for i in range(k))
    Phi=sum(T[i]*U[i]*a[i]**2 for i in range(k))+sum(
        s[i]*s[j]*C[i][j]/S for i in range(k) for j in range(i))
    B=sum(T[i]*a[i]**2+g[i]*L[i]**2 for i in range(k))
    return Phi/B,C


def euclidean_squared_distances(C):
    """Rational anchored Gram PSD, including zero pivots."""
    n=len(C)
    C=[list(map(Q,row)) for row in C]
    if any(len(row)!=n for row in C) or any(C[i][i]!=0 for i in range(n)):
        return False
    if any(C[i][j]!=C[j][i] for i in range(n) for j in range(i)):
        return False
    if not n:
        return True
    A=[[(C[i][-1]+C[j][-1]-C[i][j])/2 for j in range(n-1)]
       for i in range(n-1)]
    for i in range(n-1):
        d=A[i][i]
        if d<0: return False
        if d==0:
            if any(A[i][j] for j in range(i+1,n-1)): return False
        else:
            for j in range(i+1,n-1):
                for l in range(i+1,n-1):
                    A[j][l]-=A[j][i]*A[i][l]/d
    return True


if __name__ == "__main__":
    import sys
    q,M,*ns=sys.argv[1:]
    result=trial(tuple(map(int,ns)),Q(q),int(M),test_faces=True)
    for k,v in result.items():
        print(k, v)

"""Exact scalar budgets for the Gaussian graph DPP affinity transfer (#632).
Python 3 stdlib; rational eigenvalues; no eigensolver or Gaussian simulation.
"""
from fractions import Fraction as Q
from math import factorial


def elementary(values):
    """All elementary symmetric sums; input may be rational."""
    e = [Q(1)]
    for x in map(Q, values):
        e.append(Q(0))
        for j in range(len(e)-1, 0, -1):
            e[j] += x*e[j-1]
    return tuple(e)


def count_law(eigenvalues):
    """Exact Poisson-binomial masses, allowing hard 0 and 1."""
    p = [Q(1)]
    for x in map(Q, eigenvalues):
        if not 0 <= x <= 1:
            raise ValueError("eigenvalue outside [0,1]")
        p.append(Q(0))
        for j in range(len(p)-1, -1, -1):
            p[j] = (1-x)*p[j] + (x*p[j-1] if j else 0)
    return tuple(p)


def modal_graph_budget(eigenvalues, m, radius_sq=None):
    """Exact graph second moment and summands indexed by degree q=low selections.

    If m is below modal rank, use spectral and target complementation; ties
    to 1/2 are complemented consistently. This graph routine requires (0,1);
    the theorem includes endpoints via continuity.
    """
    lam = tuple(map(Q,eigenvalues))
    n = len(lam)
    if not 0 <= m <= n or any(not 0 < x < 1 for x in lam):
        raise ValueError("m invalid or spectrum not strictly in (0,1)")
    high = tuple(x >= Q(1,2) for x in lam)
    flipped = m < sum(high)
    if flipped:
        lam, high, m = tuple(1-x for x in lam), tuple(not t for t in high), n-m
    r = sum(high)
    d = m-r
    a = [(1-x)/x for x,h in zip(lam,high) if h]
    b = [x/(1-x) for x,h in zip(lam,high) if not h]
    A, B = sum(a,Q(0)), sum(b,Q(0))
    R2 = 1/max(Q(1),B) if radius_sq is None else Q(radius_sq)
    if R2 <= 0:
        raise ValueError("radius_sq must be positive")
    ea, eb = elementary(a), elementary(b)
    moment_by_degree = tuple((d+h,factorial(d+h)*R2**(d+h)*ea[h]*eb[d+h])
                             for h in range(min(r,len(b)-d)+1))
    p0 = Q(1)
    for x,h in zip(lam,high):
        p0 *= x if h else (1-x)
    variance = sum((x*(1-x) for x in lam),Q(0))
    minority = sum((min(x,1-x) for x in lam),Q(0))
    return dict(flipped=flipped, high_rank=r, excess=d, radius_sq=R2,
                inv_high_odds=A, low_odds=B, modal_mass=p0,
                variance=variance, minority=minority, moment_by_degree=moment_by_degree,
                graph_moment=sum((v for _,v in moment_by_degree),Q(0)),
                selected_mass=p0*sum((v/(factorial(q)*R2**q)
                                      for q,v in moment_by_degree),Q(0)))


def projection_slice_affinity_sq(n, m, residual=None):
    """Square of #627 bound for complex projections; all rational.

    residual defaults to min(m,n-m,floor sqrt(n-min(m,n-m)+1)).
    """
    if not (0 <= m <= n):
        raise ValueError("invalid slice")
    from math import isqrt
    k = min(m,n-m)
    if k == 0:
        return Q(1)
    t = min(k,isqrt(n-k+1)) if residual is None else residual
    if not 1 <= t <= k:
        raise ValueError("bad residual rank")
    N = n-k+t
    g = [Q(1,2)]  # Gamma(j+1/2)/Gamma(j)/sqrt(pi), j=1,...,t.
    for j in range(1,t):
        g.append(g[-1]*Q(2*j+1,2*j))
    prod, falling = Q(1), 1
    for j,x in enumerate(g):
        prod *= x/g[-1]
        falling *= N-j
    return min(Q(1), Q(t**t*N**t,factorial(t)*falling)*prod**2)


def exp_upper(x, tol=Q(1,10**12)):
    """Certified rational upper approximation to exp(x), x >= 0."""
    x, tol = Q(x), Q(tol)
    if x < 0 or not 0 < tol < 1:
        raise ValueError("need x >= 0 and 0 < tol < 1")
    n, term, s = 0, Q(1), Q(1)
    while True:
        nxt = term*x/(n+1)
        b = x/(n+2)
        if b < 1 and nxt/(1-b) <= tol*s:
            return s+nxt/(1-b)
        n, term, s = n+1, nxt, s+nxt


def affinity_overlap_certificate(beta_sq, eigenvalues, m):
    """Certified squared affinity and count cap; overlap^2 <= overlap_sq.

    beta_sq is any upper bound for squared projection affinity against the
    fixed-size target. Uses the exact graph moment (not the envelope exp(8mu)).
    """
    lam = tuple(map(Q,eigenvalues))
    beta_sq = Q(beta_sq)
    if not 0 <= beta_sq <= 1 or not 0 <= m <= len(lam):
        raise ValueError("invalid bound or size")
    pm = count_law(lam)[m]
    st = modal_graph_budget(lam,m)
    if pm == 0 or beta_sq == 0:
        sq = Q(0)
    elif 2*st["modal_mass"]*st["graph_moment"]*beta_sq >= pm:
        sq = pm
    else:
        pref = 2*st["modal_mass"]*st["graph_moment"]*beta_sq
        sq = min(pm,pref*exp_upper(8/st["radius_sq"]))
    return dict(affinity_sq=sq, overlap_sq=min(sq,pm*pm), size_mass=pm)

"""Exact opposite-probe covariance under a one-color quota (real CS data).

Dependencies: Python standard library. Inputs p, t, x, y have rational entries,
0<p<1, t>0, t^2=p*(1-p). x and y are nonzero and normalized internally.
The mathematical theorem allows complex probes; this checker is real rational.
Deterministic CS modes may be removed first, adjusting quota and probe scales.
This module computes signs in this model, not for arbitrary marginal tables.
"""
from fractions import Fraction as F
from itertools import combinations

def _fraction(seq):
    return tuple(map(F, seq))

def _remove(poly, p):
    out, last = [], F(0)
    for value in poly:
        last = (value - p * last) / (1 - p)
        out.append(last)
    return out

def endpoint_bad_pair(p):
    """For quota one, return a violating pair or None (all zero-cross probes nonnegative).
    No centered hypothesis. This uses squared surd comparison, not floating point.
    """
    p = _fraction(p)
    if not p or not all(0 < k < 1 for k in p):
        raise ValueError("active probabilities must be in (0,1)")
    q = [1-k for k in p]
    w = [p[k]/q[k] for k in range(len(p))]
    s = sum(w)
    for i,j in combinations(range(len(p)), 2):
        r = s*(q[j]-q[i])**2 - q[i]**2*w[j] - q[j]**2*w[i]
        if r > 0 and r*r > 4*q[i]**2*q[j]**2*w[i]*w[j]:
            return i,j
    return None

def probe_covariance(p, t, x, y, m):
    """Return exact mass, covariance, variance, and centered first coefficient.
    No vanishing-cross condition is required for exact covariance.
    leading_numerator only applies to the centered zero-cross theorem.
    """
    p,t,x,y = map(_fraction, (p,t,x,y))
    n = len(p)
    if not n or n != len(t) or n != len(x) or n != len(y):
        raise ValueError("inconsistent active-mode arrays")
    if not isinstance(m,int) or not 0 <= m <= n or not all(0<k<1 for k in p):
        raise ValueError("invalid quota or probabilities")
    v = [k*(1-k) for k in p]
    if any(t[i]<=0 or t[i]**2 != v[i] for i in range(n)):
        raise ValueError("invalid rational off-diagonal scales")
    xx,yy = sum(k*k for k in x),sum(k*k for k in y)
    if not xx or not yy:
        raise ValueError("probe directions must be nonzero")
    a,b = [k*k/xx for k in x],[k*k/yy for k in y]
    cn = [t[i]*x[i]*y[i] for i in range(n)]
    prob = [F(1)] + [F(0)]*m
    degree = 0
    for k in p:
        degree += 1
        for j in range(min(m,degree),0,-1):
            prob[j] = prob[j]*(1-k) + prob[j-1]*k
        prob[0] *= 1-k
    mass = prob[m]
    active = [i for i in range(n) if a[i] or b[i]]
    one = {k:_remove(prob,k) for k in {p[i] for i in active}}
    pair = {}
    def P(seq,k):
        return seq[k]/mass if 0<=k<=m else F(0)
    mu = {i:p[i]*P(one[p[i]],m-1) for i in active}
    cov = -sum(a[i]*b[i]*mu[i]*(1-mu[i]) for i in active)
    for i,j in combinations(active, 2):
        term = a[i]*b[j]+a[j]*b[i]
        ci = 2*cn[i]*cn[j]/(xx*yy)
        if not term and not ci:
            continue
        key = tuple(sorted((p[i],p[j])))
        if key not in pair:
            pair[key]=_remove(one[key[0]],key[1])
        seq=pair[key]
        cov -= term*(p[i]*p[j]*P(seq,m-2)-mu[i]*mu[j])
        cov -= ci*P(seq,m-1)
    slope_a = sum(a[i]*v[i] for i in range(n))
    slope_b = sum(b[i]*v[i] for i in range(n))
    cross2 = sum(cn)**2/(xx*yy)
    c2 = sum(cn[i]*p[i] for i in range(n))**2/(xx*yy)
    return dict(mass=mass, covariance=cov, variance=sum(v), centered=(sum(p)==m),
                original_cross_square=cross2, slopes=(slope_a,slope_b),
                leading_numerator=slope_a*slope_b+c2)

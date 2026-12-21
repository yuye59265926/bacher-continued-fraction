"""A260: exact one-dimensional endpoint tests for a transport cost contrast.

Coefficients ascend. Atomic laws are iterable of (position, probability).
Inputs can be int, Fraction, or rational strings. None/False means not
certified; failure of a sufficient Bernstein test is not a counterexample.
No third-party dependencies.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from math import comb


def _poly(p):
    p = list(map(F, p))
    while p and not p[-1]:
        p.pop()
    return p or [F(0)]


def _der(p):
    return _poly(i*x for i, x in enumerate(p) if i)


def _value(p, x):
    y = F(0)
    for a in reversed(p):
        y = y*x + a
    return y


def _shift(p, c):
    # p(x+c)
    return _poly(sum(p[i]*comb(i, j)*c**(i-j) for i in range(j, len(p)))
                 for j in range(len(p)))


def _sub(p, q):
    return _poly((p[i] if i < len(p) else 0) - (q[i] if i < len(q) else 0)
                 for i in range(max(len(p), len(q))))


def _mul(p, q):
    ans = [F(0)]*(len(p)+len(q)-1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            ans[i+j] += x*y
    return _poly(ans)


def _bernstein(p, a, b):
    power = [v*(b-a)**j for j, v in enumerate(_shift(p, a))]
    n = len(power)-1
    return tuple(sum(power[j]*F(comb(i,j), comb(n,j)) for j in range(i+1))
                 for i in range(n+1))


def _cert(p, a, b, strict, depth):
    cs = _bernstein(p, a, b)
    if min(cs) > 0 or (not strict and min(cs) >= 0):
        return True
    if not depth or a == b or max(cs) < 0:
        return False
    mid = (a+b)/2
    return (_cert(p,a,mid,strict,depth-1) and
            _cert(p,mid,b,strict,depth-1))


def _limits(lo, hi, depth):
    lo, hi = F(lo), F(hi)
    if lo > hi or not isinstance(depth, int) or depth < 0:
        raise ValueError("invalid interval or subdivision depth")
    return lo, hi


def certify_curvature_window(h, dlo, dhi, depth=4):
    """Sufficient exact certificate: h''>0 and log(h'') convex on [dlo,dhi]."""
    a, b = _limits(dlo, dhi, depth)
    h2 = _der(_der(_poly(h)))
    h3 = _der(h2)
    numerator = _sub(_mul(h2, _der(h3)), _mul(h3, h3))
    return _cert(h2, a, b, True, depth) and _cert(numerator, a, b, False, depth)


def _law(law):
    d = {}
    for x, w in law:
        x, w = F(x), F(w)
        if w < 0:
            raise ValueError("negative weight")
        if w:
            d[x] = d.get(x, F(0)) + w
    if sum(d.values()) != 1:
        raise ValueError("weights must sum to one")
    return tuple(sorted(d.items()))


def quantile_cells(alpha, beta):
    """Common quantile cells as (alpha position, beta position, length)."""
    aa, bb = _law(alpha), _law(beta)
    i = j = 0
    a, u = aa[0]
    b, v = bb[0]
    out = []
    while i < len(aa) and j < len(bb):
        w = min(u,v)
        out.append((a,b,w))
        u, v = u-w, v-w
        if not u:
            i += 1
            if i < len(aa):
                a,u = aa[i]
        if not v:
            j += 1
            if j < len(bb):
                b,v = bb[j]
    return tuple(out)


def _window(cells, lo, hi):
    xs = [p for a,b,w in cells for p in (a,b)]
    return lo-max(xs), hi-min(xs)


def certify_instance(h, alpha, beta, lo, hi, depth=4):
    """Data-dependent sufficient certificate, possibly beyond curvature window.

    Require convexity over the displacement window and ratio monotonicity only
    for an earlier increasing versus later decreasing quantile cell.
    """
    lo, hi = _limits(lo, hi, depth)
    cells = quantile_cells(alpha,beta)
    if lo == hi:
        return True
    h2 = _der(_der(_poly(h)))
    if not _cert(h2, *_window(cells,lo,hi), False, depth):
        return False
    if h2 == [0]:
        return True
    h1 = _der(_poly(h))
    earlier = []
    for a,b,w in cells:
        if a == b:
            continue
        G = _sub(_shift(h1,-min(a,b)),_shift(h1,-max(a,b)))
        if a < b:
            earlier.append((G,_der(G)))
        else:
            Gp = _der(G)
            for P,Pp in earlier:
                if not _cert(_sub(_mul(Pp,G),_mul(P,Gp)),lo,hi,False,depth):
                    return False
    return True


def endpoint_optimum(h, alpha, beta, lo, hi):
    """Exact (contrast, mass at lo) among endpoint targets if h is convex on D.

    This scan does NOT by itself certify a max over the entire interval.
    """
    lo, hi = _limits(lo,hi,0)
    h = _poly(h)
    cells = quantile_cells(alpha, beta)
    def interval_score(a,b,y):
        return _value(h,y-a)-_value(h,y-b)
    v = sum(w*interval_score(a,b,hi) for a,b,w in cells)
    best, best_t, t = v, F(0), F(0)
    for a,b,w in cells:
        t += w
        v += w*(interval_score(a,b,lo)-interval_score(a,b,hi))
        if v > best:
            best,best_t = v,t
    return best,best_t


@dataclass(frozen=True)
class Gap:
    alpha: tuple
    beta: tuple
    endpoints: tuple
    probe: F
    endpoint_value: F
    probe_value: F
    endpoint_derivatives: tuple

    @property
    def gap(self):
        return self.probe_value-self.endpoint_value


def two_cell_gap(h, x1, x2, width, lo, hi, weight=None, probe=None, depth=4):
    """Certify a strict open-vs-endpoints gap from two opposite windows.

    Return None if curvature, ratio reversal, or a supplied weight/probe does
    not certify. The automatic rational probe beats both endpoint values.
    The probe gives a lower bound, not generally the exact interval optimum.
    """
    lo, hi = _limits(lo,hi,depth)
    x1,x2,d = map(F,(x1,x2,width))
    if not (lo < hi and 0 < d <= x2-x1):
        raise ValueError("require lo<hi and two positive ordered windows")
    h = _poly(h)
    h1 = _der(h)
    h2 = _der(h1)
    if h2 == [0] or not _cert(h2,lo-x2-d,hi-x1,False,depth):
        return None
    def p(y,x):
        return _value(h1,y-x)-_value(h1,y-x-d)
    PL, NL, PR, NR = p(lo,x1), p(lo,x2), p(hi,x1), p(hi,x2)
    if min(PL,NL,PR,NR) <= 0 or not PL*NR > PR*NL:
        return None
    l, r = NL/(PL+NL), NR/(PR+NR)
    w = (l+r)/2 if weight is None else F(weight)
    if not l < w < r:
        return None
    left,right = w*PL-(1-w)*NL, w*PR-(1-w)*NR
    def val(y):
        return (w*(_value(h,y-x1)-_value(h,y-x1-d)) +
                (1-w)*(_value(h,y-x2-d)-_value(h,y-x2)))
    v0,v1 = val(lo),val(hi)
    e = max(v0,v1)
    if probe is None:
        anchor, direction = (lo,1) if v0 >= v1 else (hi,-1)
        step=(hi-lo)/2
        probe=anchor+direction*step
        while val(probe) <= e:
            step /= 2
            probe=anchor+direction*step
    else:
        probe=F(probe)
        if not lo < probe < hi or val(probe) <= e:
            return None
    return Gap(((x1,w),(x2+d,1-w)), ((x1+d,w),(x2,1-w)),
               (lo,hi),probe,e,val(probe),(left,right))

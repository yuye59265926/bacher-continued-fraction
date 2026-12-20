"""A135: two-mirror sphere budgets and finite-projection null switches.

All certificate quantities are exact Fractions. Reflection chain is a
separate floating-point diagnostic, not an interval arithmetic certificate.
No dependencies beyond the Python standard library.
"""
from collections import defaultdict
from fractions import Fraction
from math import gcd, isfinite, pi, sin


def rotation_grid_bound(angle_lo, angle_hi, numerator, denominator,
                        projection_error_sum, smoothing):
    """Upper bound on sphere W1 given two projection W1 errors.

    The sphere is the Euclidean unit sphere, angle/pi lies in the supplied
    rational interval, and projection_error_sum is an upper bound on the
    SUM of the two discrepancies. Supply rational inputs. numerator /
    denominator is any reduced rational; it need not be a convergent.
    """
    lo, hi, delta, h = map(Fraction, (angle_lo, angle_hi,
                                      projection_error_sum, smoothing))
    q = int(denominator)
    if q != denominator or q < 1 or int(numerator) != numerator or gcd(numerator, q) != 1:
        raise ValueError("grid needs a reduced rational and positive denominator")
    if not (0 <= lo <= hi <= 1) or delta < 0 or h <= 0:
        raise ValueError("invalid angle interval, error, or smoothing")
    approx = Fraction(numerator, q)
    e = max(abs(lo - approx), abs(hi - approx))
    return min(Fraction(2), 3*h + 8*q*e + Fraction(4,q) + q*delta*(1+1/h))


def convergent_bound(denominator, projection_error_sum, smoothing):
    """Same, assuming the denominator is that of a true angle convergent."""
    q = int(denominator)
    delta, h = map(Fraction, (projection_error_sum, smoothing))
    if q != denominator or q < 1 or delta < 0 or h <= 0:
        raise ValueError("invalid denominator, error, or smoothing")
    return min(Fraction(2), 3*h + Fraction(12,q) + q*delta*(1+1/h))


def reflection_chain(angle_ratio, count):
    """Numerical witness; returns plus angles, minus angles, 2nd error, W1 dual lower.

    Do not use floats here to infer exact cancellation at a rational angle
    or bounds controlled by errors below floating-point resolution.
    """
    b = float(angle_ratio)
    if not isfinite(b) or not 0 <= b <= 1 or int(count) != count or count < 1:
        raise ValueError("invalid angle or count")
    q = int(count)
    e = q*b - round(q*b)
    t = pi/(2*q) - pi*e
    p = tuple((2*i+1)*pi*b + t for i in range(q))
    signal = abs(sin(q*pi*e)/(q*sin(pi*e))) if e else 1.
    return p, tuple(-v for v in p), 2*sin(pi/(2*q))*abs(sin(pi*e))/q, 4*signal/(pi*q)


def odd_projection_switch(center, steps):
    """Exact signed point measure with a null projection per kernel step.

    Returns a dict rational_coordinate_tuple -> nonzero integer coefficient.
    Pass one step in each desired projection kernel. Empty output indicates
    centre/step collisions cancelled the entire witness, not uniqueness.
    The signed law is antipodally odd, so even (in particular radial)
    test functions cannot distinguish its positive/negative parts.
    Complexity: exponential in the number of steps.
    """
    c = tuple(map(Fraction, center))
    S = tuple(tuple(map(Fraction, v)) for v in steps)
    if not c or not S or any(len(v) != len(c) or not any(v) for v in S):
        raise ValueError("nonempty center and nonzero matching steps required")
    M = {c: 1}
    for v in S:
        nxt = defaultdict(int, M)
        for p, a in M.items():
            nxt[tuple(x+y for x,y in zip(p,v))] -= a
        M = {p:a for p,a in nxt.items() if a}
    out = defaultdict(int, M)
    for p, a in M.items():
        out[tuple(-x for x in p)] -= a
    return {p:a for p,a in out.items() if a}

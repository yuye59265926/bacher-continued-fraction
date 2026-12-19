"""Rational arc-length certificates for a curvature-supported minimizer path.

Provide proved midpoint-ball coefficient c, strong-convexity bound m*t,
gradient cap L for G, and relative gradient lower bound b*gap**theta
for F. These are certificates for assumptions, not fitted sample rates.

Example: python normal_energy_tail.py tail 1/64 2 4/3 1/2 1 1/8 1 3
Fields after 'tail': t D gamma theta b c m L.
Only the Python standard library is needed.
"""
from argparse import ArgumentParser
from fractions import Fraction as Q


def _floor_log2(x):
    k = x.numerator.bit_length() - x.denominator.bit_length()
    return k - int(x < Q(2)**k)


def _ceil_log2(x):
    k = _floor_log2(x)
    return k + int(x > Q(2)**k)


def power_upper(base, exponent):
    """Exact rational upper bound: at most a factor two for positive input."""
    x, e = Q(base), Q(exponent)
    if not e and x >= 0:
        return Q(1)
    if x == 0 and e > 0:
        return Q(0)
    if x <= 0:
        raise ValueError("a positive base is required")
    if e < 0:
        x, e = 1/x, -e
    h = _ceil_log2(x**e.numerator)
    return Q(2)**(-((-h)//e.denominator))


def gap_envelope(beta, error_constant, gradient_G_cap):
    """d(x,argmin F) <= C gap**beta gives gap(x_t) <= D*t**gamma."""
    beta, C, L = map(Q, (beta, error_constant, gradient_G_cap))
    if not 0 <= beta < 1 or C < 0 or L < 0:
        raise ValueError("need beta in [0,1) and nonnegative C,L")
    gamma = 1/(1-beta)
    return power_upper(C*L, gamma), gamma


def _normal_parameters(theta, b, c, m, L):
    theta, b, c, m, L = map(Q, (theta, b, c, m, L))
    if not 0 <= theta < 1 or min(b, c, m) <= 0 or L < 0:
        raise ValueError("need theta in [0,1), positive b,c,m, and L >= 0")
    rho = 1-theta
    return rho, b*min(m/L, 4*c) if L else None


def normal_tail(t, D, gamma, theta, b, c, m, L):
    """Upper bound on length from 0 to t. The gap power holds on (0,t]."""
    t, D, gamma = map(Q, (t,D,gamma))
    rho, K = _normal_parameters(theta,b,c,m,L)
    if t < 0 or D < 0 or gamma <= 0:
        raise ValueError("need t,D >= 0 and gamma > 0")
    if not t or not D or K is None:
        return Q(0)
    eta = gamma*rho/2
    return (2/min(eta,1) * power_upper(1/(K*rho),Q(1,2))
            * power_upper(D,rho/2) * power_upper(t,eta))


def normal_annulus(a, d, ga, gd, theta, b, c, m, L):
    """Exact rational upper bound using the exact endpoint gaps ga, gd."""
    a,d,ga,gd = map(Q,(a,d,ga,gd))
    rho,K = _normal_parameters(theta,b,c,m,L)
    if not 0 < a <= d or not 0 <= ga <= gd:
        raise ValueError("need 0 < a <= d and 0 <= ga <= gd")
    if K is None or a == d or ga == gd:
        return Q(0)
    incr = power_upper(gd-ga,rho)
    if ga:
        incr = min(incr,rho*power_upper(ga,rho-1)*(gd-ga))
    return power_upper(_ceil_log2(d/a)*incr/(K*rho), Q(1,2))


def nonzero_endpoint(q, c, grad_F_lipschitz, L):
    """Return (cutoff, slope) for length(0,t) <= slope*t. q is a lower
    bound for ||grad F(x0)||, and the F gradient is M-Lipschitz on P.
    No m is needed to compute the cutoff; uniqueness/local continuity
    are still mathematical assumptions of the path theorem.
    """
    q,c,M,L = map(Q,(q,c,grad_F_lipschitz,L))
    if min(q,c) <= 0 or min(M,L) < 0:
        raise ValueError("need positive q,c and nonnegative M,L")
    if not L:
        return None,Q(0)
    return q/(2*L*(1+M/(2*c*q))), L/(2*c*q)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("tail","annulus","nonzero","gap"))
    parser.add_argument("parameters", nargs="+")
    ns = parser.parse_args()
    method, count = {"tail":(normal_tail,8),"annulus":(normal_annulus,9),
                     "nonzero":(nonzero_endpoint,4),"gap":(gap_envelope,3)}[ns.mode]
    if len(ns.parameters) != count:
        parser.error("wrong number of parameters")
    try:
        ans = method(*map(Q,ns.parameters))
    except ValueError as exc:
        parser.error(str(exc))
    print(*(ans if isinstance(ans,tuple) else (ans,)))


if __name__ == "__main__":
    main()

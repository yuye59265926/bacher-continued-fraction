"""A136: exact sphere-slicing dimension/spectral and random-probe budgets.

The upper bound uses codimension-one Haar projections of laws on a common
unit Euclidean sphere. The rank bound is for O(d-k)-invariants among real
spherical harmonics, and is NOT a numerical tomographic reconstruction.
"""
from fractions import Fraction
from math import comb


def harmonic_dimension(dimension, degree):
    """Dimension of real degree-l spherical harmonics in R^d."""
    d, l = dimension, degree
    if not isinstance(d, int) or not isinstance(l, int) or d < 2 or l < 0:
        raise ValueError("integer d>=2 and l>=0 required")
    return comb(l+d-1, d-1) - (comb(l+d-3,d-1) if l >= 2 else 0)


def invariant_rank(dimension, projection_dimension, degree):
    """Rank of conditional spherical averaging over a fixed k-plane fiber."""
    n = harmonic_dimension(dimension, degree)
    k = projection_dimension
    if not isinstance(k, int) or not 1 <= k < dimension:
        raise ValueError("integer 1<=k<d required")
    rank = comb(degree+k-1,k-1)
    return rank, n, Fraction(rank,n)


def mirror_multiplier(dimension, degree):
    """Eigenvalue of normalized squared fold-weight reflected kernel, d>=5."""
    d, l = dimension, degree
    harmonic_dimension(d,l)
    if d < 5:
        raise ValueError("this branch is for d>=5")
    a = Fraction(d-4,2)
    return a*(a+1)*(a+2)/((a+l)*(a+l+1)*(a+l+2))


def inverse_correction_multiplier(dimension, degree):
    """Multiplier of J in (I+K)^(-1)=I-J, d>=5."""
    m = mirror_multiplier(dimension, degree)
    return m/(1+m)


def haar_upper(dimension, average_error, angular_quadrature_error=0):
    """W1 upper bound from codim-1 Haar average, or a finite approximate mean.

    If observations are not Haar averaged, angular_quadrature_error must
    upper-bound chordal W1 of the direction sampling law to Haar on the
    unit normal sphere (absolute orientation is accepted). In either case
    average_error must already include any mean measurement error budget.
    """
    harmonic_dimension(dimension,0)
    e, v = Fraction(average_error), Fraction(angular_quadrature_error)
    if e < 0 or v < 0:
        raise ValueError("error budgets must be nonnegative")
    return min(Fraction(2),24*dimension*(e+2*v))


def iid_probe_count(dimension, failure_probability):
    """A conservative K for per-fixed-pair W1 <= 48 d * empirical mean.

    Returns integer count using bit-dyadic confidence, no floats or logs.
    Not uniform over pairs chosen after observing the normal directions.
    """
    harmonic_dimension(dimension,0)
    p = Fraction(failure_probability)
    if not 0 < p < 1:
        raise ValueError("probability must strictly lie between 0 and 1")
    j = max(1,p.denominator.bit_length()-p.numerator.bit_length())
    if (p.numerator << j) < p.denominator:
        j += 1
    return 192*dimension*j

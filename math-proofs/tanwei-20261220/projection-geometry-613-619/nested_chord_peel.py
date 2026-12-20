"""A138 exact budgets for nested convex interfaces and a compact radius grid.

No dependency. Continuous geometry constants must be proved separately;
the tool does not approximate signed input measures or solve tomography.
"""
from fractions import Fraction as F


def local_gap_lower(surface_dimension,a,b,eta,M,r):
    """A lower bound for the quadratic-chord local signless operator.

    On the normalized boundary assume a t^q <= mass(B(x,t)) <= b t^q
    for the relevant radii, reciprocal incidence ratio in [1/M,M],
    and nonnegative chord gate identically 1 on distances <= r.
    """
    q=surface_dimension
    a,b,eta,M,r=map(F,(a,b,eta,M,r))
    if not isinstance(q,int) or q<1 or not (0<a<=b and 0<eta<F(1,3) and M>=1 and r>0):
        raise ValueError("invalid dimension or local geometric data")
    if 4*b*eta**q > a/F(3**q):
        raise ValueError("eta too large for the local excluded-volume proof")
    return eta**2*a*a*r**(q+2)/(72*b*M*M*3**(2*q))


def short_chord_misses(chord_length_upper,normal_support_upper,inner_clearance):
    """Sufficient strict test: every short chord misses all inner support.

    inner_clearance is a lower Euclidean distance of inner support from
    this boundary. normal_support_upper is the C in <nu_x,x-y> <= C h^2.
    """
    h,C,gap=map(F,(chord_length_upper,normal_support_upper,inner_clearance))
    if h<0 or C<=0 or gap<=0:
        raise ValueError("require h>=0, C>0 and gap>0")
    return C*h*h < 2*gap


def peeling_bound(layer_constants,average_distance):
    """Outer-first certified product bound with caller-supplied layer norms."""
    d=F(average_distance)
    if d<0:
        raise ValueError("average must be nonnegative")
    total=d
    for c in layer_constants:
        c=F(c)
        if c<0:
            raise ValueError("layer constants must be nonnegative")
        total*=1+c
    return total-d


def radius_band(index):
    """Return (left radius, band width, number of steps, mesh, frequency).

    This representation avoids enumerating the exponentially many radii.
    """
    j=index
    if not isinstance(j,int) or j<1:
        raise ValueError("band index must be a positive integer")
    u=1+F(1,2**j)
    width=F(1,2**(j+3))
    N=2**(j**3)
    return u,width,N,width/N,2**(j*j)


def nearest_band_radius(index,radius):
    """Round a radius inside this band to a nearest specified grid node."""
    u,w,N,mesh,_=radius_band(index)
    t=F(radius)
    if not u<=t<=u+w:
        raise ValueError("radius lies outside the selected band")
    g=(t-u)/mesh
    i=(2*g.numerator+g.denominator)//(2*g.denominator)
    if not 0<=i<=N:
        raise AssertionError("band rounding index out of range")
    return u+i*mesh

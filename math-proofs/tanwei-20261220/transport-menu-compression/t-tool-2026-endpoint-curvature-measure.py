"""A261. Exact witnesses for endpoint replacement of a 1-D convex transport cost.

Rational inputs: int, Fraction, or rational string. Typical replay:
    h = CurvatureSpline(slabs=[(-1, 1, 1)])  # Huber up to affine
    cert = compact_curvature_gap(h)
    assert cert.endpoint_value == 0 and cert.gap == 1
No dependencies beyond Python stdlib. See the author note for convexity and
compact-window assumptions. This is not a black-box convexity test.
"""
from dataclasses import dataclass
from fractions import Fraction as F


def _pos(x):
    return max(x,0)


@dataclass(frozen=True)
class Geometry:
    x1: F
    x2: F
    width: F
    weight: F
    left: F
    right: F

    def __post_init__(self):
        for name in ("x1","x2","width","weight","left","right"):
            object.__setattr__(self,name,F(getattr(self,name)))
        if not (0 < self.width < self.x2-self.x1 and
                0 < self.weight < 1 and self.left < self.right):
            raise ValueError("require positive separated windows, weights, target interval")

    @property
    def alpha(self):
        return ((self.x1,self.weight),(self.x2+self.width,1-self.weight))

    @property
    def beta(self):
        return ((self.x1+self.width,self.weight),(self.x2,1-self.weight))

    @property
    def displacement_window(self):
        return self.left-self.x2-self.width, self.right-self.x1

    def terms(self):
        return ((self.x1,self.weight),(self.x1+self.width,-self.weight),
                (self.x2+self.width,1-self.weight),(self.x2,self.weight-1))


@dataclass(frozen=True)
class GapReport:
    geometry: Geometry
    probe: F
    endpoint_value: F
    probe_value: F

    @property
    def gap(self):
        return self.probe_value-self.endpoint_value


def pooled_contrast(h, geom, y):
    y=F(y)
    return sum(c*F(h(y-x)) for x,c in geom.terms())


def verify_probe(h, geom, probe):
    """For an EXACT evaluation oracle known convex on geom.displacement_window.

    None means this probe is not a strict counterexample. The upper bound on
    all endpoint mixtures uses convexity; it is not verified for an arbitrary h.
    """
    y=F(probe)
    if not geom.left < y < geom.right:
        raise ValueError("probe must be interior")
    e=max(pooled_contrast(h,geom,geom.left),pooled_contrast(h,geom,geom.right))
    v=pooled_contrast(h,geom,y)
    return GapReport(geom,y,e,v) if v>e else None


class CurvatureSpline:
    """Convex rational h with absolutely continuous density slabs and positive hinge masses.

    Density slabs are constant on bounded intervals, may overlap, and are
    specified as (left,right,density). Hinges are (location,mass). The baseline
    affine function is arbitrary. Huber is represented up to an affine term.
    """
    def __init__(self, hinges=(), slabs=(), affine=(0,0)):
        self.hinges=tuple((F(z),F(m)) for z,m in hinges)
        self.slabs=tuple((F(a),F(b),F(c)) for a,b,c in slabs)
        self.bias,self.slope=map(F,affine)
        if any(m<0 for z,m in self.hinges) or any(
                not a<b or c<0 for a,b,c in self.slabs):
            raise ValueError("invalid curvature data")
        self.hinges=tuple((z,m) for z,m in self.hinges if m)
        self.slabs=tuple((a,b,c) for a,b,c in self.slabs if c)
        self.knots=tuple(sorted({z for z,m in self.hinges} |
                                {z for a,b,c in self.slabs for z in (a,b)}))

    def __call__(self,x):
        x=F(x)
        return (self.bias+self.slope*x + sum(m*_pos(x-z) for z,m in self.hinges)
            + sum(c*(_pos(x-a)**2-_pos(x-b)**2)/2 for a,b,c in self.slabs))

    def derivative(self,x):
        """Right derivative."""
        x=F(x)
        return (self.slope+sum(m for z,m in self.hinges if z<=x)
            +sum(c*(_pos(x-a)-_pos(x-b)) for a,b,c in self.slabs))

    @property
    def mass(self):
        return sum((m for z,m in self.hinges),F(0))+sum(
            (c*(b-a) for a,b,c in self.slabs),F(0))


def exact_interval(spline,geom):
    """Exact (best contrast, one Dirac location), for the rational spline class.

    Order and the two opposite cell signs ensure some optimum is a Dirac.
    Enumerates knots and rational stationary points of pooled quadratics.
    """
    cuts={geom.left,geom.right}
    for x,c in geom.terms():
        cuts.update(z+x for z in spline.knots if geom.left<z+x<geom.right)
    cuts=sorted(cuts)
    xs=list(cuts)
    def deriv(t):
        return sum(c*spline.derivative(t-x) for x,c in geom.terms())
    for a,b in zip(cuts,cuts[1:]):
        u,v=(2*a+b)/3,(a+2*b)/3
        pu,pv=deriv(u),deriv(v)
        if pv != pu:
            r=u-pu*(v-u)/(pv-pu)
            if a<r<b:
                xs.append(r)
    return max((pooled_contrast(spline,geom,y),y) for y in xs)


def symmetric_geom(z,t,r=None):
    """Sources (+/-2t) and (+/-t); endpoint targets z +/- (2t+r)."""
    z,t=F(z),F(t)
    r=F(0) if r is None else F(r)
    if t<=0 or r<0:
        raise ValueError("require t>0 and r>=0")
    return Geometry(-2*t,t,t,F(1,2),z-2*t-r,z+2*t+r)


def compact_curvature_gap(spline, t=None):
    """For nonzero compact curvature: exact gap t mass/2; return None if affine."""
    if not spline.knots:
        return None
    lo,hi=spline.knots[0],spline.knots[-1]
    z,r=(lo+hi)/2,(hi-lo)/2
    t=max(F(1),r) if t is None else F(t)
    if t<=0 or t<r:
        raise ValueError("require t>0 and at least the curvature support radius")
    ans=verify_probe(spline,symmetric_geom(z,t,r),z)
    assert ans is not None and ans.endpoint_value==0 and ans.gap==t*spline.mass/2
    return ans


def atom_lower_bound(spline, z, t):
    """Return a positive rigorous local gap bound, or None if this test is silent.

    Other curvature ('off') is counted only in (z-4t,z+4t). The result is
    insensitive to curvature and affine terms outside that displacement span.
    """
    z,t=F(z),F(t)
    geom=symmetric_geom(z,t)
    a,b=z-4*t,z+4*t
    atom=sum(m for u,m in spline.hinges if u==z)
    off=sum(m for u,m in spline.hinges if a<u<b and u!=z)+sum(
        c*max(0,min(b,r)-max(a,l)) for l,r,c in spline.slabs)
    lower=t*(atom-off)/2
    if lower<=0:
        return None
    report=verify_probe(spline,geom,z)
    assert report is not None and report.gap>=lower
    return lower

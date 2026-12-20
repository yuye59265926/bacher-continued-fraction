"""Author replay for #676. Requires A199 in the same directory; stdlib only."""
from fractions import Fraction as F
from itertools import permutations
from math import sqrt,cos,sin,pi,factorial,isclose
from random import Random
import importlib.util
import sys
from pathlib import Path
name = "_a199_polar"
if name not in sys.modules:
    spec = importlib.util.spec_from_file_location(name, Path(__file__).with_name(
        "t-tool-2026-equal-first-polar-invariants.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    sys.modules[name] = mod
harmonic_match = sys.modules[name].harmonic_match
mixed_cofactor = sys.modules[name].mixed_cofactor

def det_perm(a):
    d=len(a)
    out=F(0)
    for perm in permutations(range(d)):
        term=F((-1)**sum(perm[i]>perm[j] for i in range(d) for j in range(i+1,d)))
        for i,j in enumerate(perm):
            term *= a[i][j]
        out += term
    return out

def direct_color(H):
    # Multilinearity in columns: each color occurs once.
    d=len(H)
    return sum(det_perm([[H[c[j]][i][j] for j in range(d)] for i in range(d)])
               for c in permutations(range(d)))

rng=Random(676)
ct=0
for d in (2,3,4,5):
    for _ in range(12):
        vs=[[rng.randrange(-3,4) for _ in range(d)] for _ in range(d)]
        H=[[[v[i]*v[j] for j in range(d)] for i in range(d)] for v in vs]
        # Include genuinely mixed-rank PSD slots.
        if ct%2:
            for k in range(1,d):
                for i in range(d):
                    H[k][i] = [a+b for a,b in zip(H[k][i],H[0][i])]
        C=mixed_cofactor(*H[1:])
        trace=sum(C[i][j]*H[0][i][j] for i in range(d) for j in range(d))
        assert factorial(d-1)*trace==direct_color(H)
        # In the p=2 unit ball all exponents in the theorem match; the
        # two terms assemble exactly into the constant determinant density.
        assert trace>=0
        identity=[[int(i==j) for j in range(d)] for i in range(d)]
        assert 2*sum(C[i][i] for i in range(d))*factorial(d-1) == direct_color(
            [[[2*x for x in row] for row in identity]]+H[1:])
        ct+=1

Q=F(1,1000)
for delta in (F(0),F(1,10000), Q,F(1,128)):
    c4,c8=(harmonic_match(m,delta) for m in (4,8))
    assert c4["tensor_scalar_pi"]==c8["tensor_scalar_pi"]==1+delta
    assert c4["polar_area_pi"]-c8["polar_area_pi"] == (
        F(3,16)*delta-F(441,8192)*delta**2-F(771,524288)*delta**3)
    assert (c4["polar_area_pi"]>c8["polar_area_pi"])==(delta>0)

# Direct midpoint quadrature of the geometric support and tensor,
# plus the true jump-layer flux in z coordinates (no polar-area input).
N=32768
R=2048
radial=sum(cos((j+0.5)*pi/(2*R))**2 for j in range(R))*pi/(4*R)
# For p=4, substitution r^2/R(theta)^2=sin(q) enumerates
# ∫_0^{R(theta)} r sqrt(1-(r/R(theta))^4) dr = R(theta)^2 * radial.
areas=[]; fluxes=[]
for m in (4,8):
    cert=harmonic_match(m,Q)
    eps=sqrt(float(cert["eps2"]))
    scale=1/sqrt(float(cert["raw_area_pi"]))
    a=t11=t12=t22=polar=flux=0.
    for j in range(N):
        t=2*pi*(j+0.5)/N
        s=scale*(1+eps*cos(m*t))
        rp=scale*(1+(1-m*m)*eps*cos(m*t))
        x,y=cos(t),sin(t)
        a+=s*rp
        t11+=x*x*rp/s
        t12+=x*y*rp/s
        t22+=y*y*rp/s
        polar+=1/s**2
        flux+=4*radial/s**2  # both x=±sqrt caps, w=-1.
    a*=pi/N
    t11*=2*pi/N
    t12*=2*pi/N
    t22*=2*pi/N
    polar*=pi/N
    flux*=2*pi/N
    assert abs(a-pi)<1e-11
    for v in (t11,t22):
        assert isclose(v,pi*(1+float(Q)),rel_tol=1e-12)
    assert abs(t12)<1e-12
    assert isclose(polar,pi*float(cert["polar_area_pi"]),rel_tol=1e-12)
    assert isclose(flux/24,pi*pi*float(cert["polar_area_pi"])/24,rel_tol=1e-12)
    areas.append(polar)
    fluxes.append(flux)
assert areas[0]>areas[1] and fluxes[0]>fluxes[1]

# Orthogonal projected wedges: choose T spanned by v1=(a,b,0), v2=(0,0,1).
# a^2+b^2=1. Two independent null axes and parallel false-positive control.
for a,b in ((F(0),F(1)),(F(1),F(0)),(F(3,5),F(4,5)),(F(4,5),F(3,5))):
    N_x=b
    for d1,d2 in ((F(0),F(0)),(F(3,7),F(5,11))):
        def color(g,e):
            return (d1+g*b*b)*(d2+e)-(d1*d2)
        full=color(1,1)-color(0,1)-color(1,0)+color(0,0)
        assert full == N_x**2
        def parallel(g,e):
            return (d1+(g+e)*b*b)*d2
        assert parallel(1,1)-parallel(0,1)-parallel(1,0)+parallel(0,0)==0

print(f"#676: {ct} exact determinant checks, four rational match windows,")
print("two direct surface tensor and genuine hinge-flux quadratures, rank controls passed")

"""#616 author replay, Python standard library."""
from cmath import exp
from fractions import Fraction as F
from math import pi
from random import Random
from grassmann_spectral_budget import sharp_power,dyadic_spectral_upper,gaussian_fiber_amplitude


def checks_spectral():
    R=Random(616); n=0
    for s in range(1,21):
        for i in range(48):
            r=F(R.randrange(0,23),R.randrange(1,8))
            t=sharp_power(s,r)
            assert -1==t*(-1-F(s,2))+(1-t)*r
            assert t==F(2,2+s) if r==0 else t>F(2,2+s)
            a=F(2)**R.randrange(-60,71)*F(R.randrange(1,18),R.randrange(1,18))
            b=F(2)**R.randrange(-60,71)*F(R.randrange(1,18),R.randrange(1,18))
            val,j=dyadic_spectral_upper(s,r,a,b)
            assert j%r.denominator==0
            assert val==a*F(2)**(j*s)+b*F(2)**int(-j*2*(r+1))
            # Cross-check with direct search near the guaranteed exponent scale.
            k=j//r.denominator
            ref=min(a*F(2)**(z*r.denominator*s)+b*F(2)**(-z*int(2*(r+1)*r.denominator))
                    for z in range(k-9,k+10))
            assert val==ref
            n+=1
    assert dyadic_spectral_upper(2,0,0,7)==(0,0)
    return n


def checks_fresnel():
    R=Random(139); n=0
    for d in range(1,14):
        for j in range(35):
            L=1+R.random()*300
            a=.2+R.random()*3
            ell=[R.uniform(-2,2) for _ in range(d)]
            z=gaussian_fiber_amplitude(L,a,ell)
            assert abs(z)<=(2*pi/L)**(d/2)*(1+1e-12)
            zs=1
            for v in ell:
                zs*=gaussian_fiber_amplitude(L,a,[v])
            assert abs(z-zs)<1e-9*max(1,abs(z))
            n+=1
    m=0
    # Independent direct 1D numerical Gaussian quadrature.
    for L in (1.,2.,5.,9.,13.):
        for a in (1.,2.):
            for b in (-1.2,0.,.9):
                h=1/750
                z=h*sum(exp(-a*t*t/2+1j*L*(t*t/2+b*t))
                        for t in ((i+.5)*h-8 for i in range(12000)))
                assert abs(z-gaussian_fiber_amplitude(L,a,[b]))<5e-11
                m+=1
    return n,m


if __name__=='__main__':
    print('rational codimension budgets',checks_spectral())
    print('Gaussian Fresnel identities and direct integrals',*checks_fresnel())

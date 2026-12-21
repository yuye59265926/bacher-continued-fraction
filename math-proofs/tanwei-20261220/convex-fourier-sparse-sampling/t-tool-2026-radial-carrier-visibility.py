"""A311: rational spectral visibility and blind-pair certificates, real radial bodies.

rho(alpha)=1+t cos(n alpha+phase), n odd >=3, 0<=t<=1/(16 n^2).
Y=(2*pi)^-1 times the Fourier transform of the indicator and I=|Y|^2.
All certificates use Fraction; the range is 0<r<=1.
"""
from fractions import Fraction as F
from math import comb, factorial, pi


def _args(n,t,r):
    t,r=F(t),F(r)
    if type(n) is not int or n<3 or not n%2 or not 0<=t<=F(1,16*n*n):
        raise ValueError("odd n>=3 and convex window 0<=t<=1/(16*n*n)")
    if not 0<r<=1:
        raise ValueError("rational certificate is implemented for 0<r<=1")
    return t,r


def radial_area_intensity(t):
    """Exact at zero radius, normalized as in the paper."""
    t=F(t)
    return (1+t*t/2)**2/4


def angle_plan(n,phase_only=False):
    """Geometric angles. Sharp theorem applies for sufficiently large n."""
    if type(n) is not int or n<3 or not n%2:
        raise ValueError("odd n>=3")
    if phase_only:
        return (0.,pi/(4*n))
    return tuple(pi*j/(3*n) for j in range(3))


def radial_power_mode(D,j,t):
    """Exact coefficient of exp(i*j*u) in (1+t cos u)^D."""
    if D<0:
        raise ValueError("nonnegative integer degree")
    t=F(t)
    j=abs(j)
    return sum((F(comb(D,l)*comb(l,(l-j)//2))*(t/2)**l
                for l in range(j,D+1,2)),F(0))


def fourier_radius_mode(n,t,r,j,K=24):
    """Rigorous interval for u_|j|, real coefficient before (-i)^|jn|."""
    t,r=_args(n,t,r)
    if type(j) is not int or type(K) is not int or K<1:
        raise ValueError("integer mode and positive Bessel truncation")
    j=abs(j)
    x=r*(1+t)/2
    ell=j*n
    val=F(0)
    for k in range(K):
        D=ell+2*k+2
        val+=(-1)**k*(r/2)**(ell+2*k)*radial_power_mode(D,j,t)/(
            factorial(k)*factorial(ell+k)*D)
    D=ell+2*K+2
    first=(1+t)**2*x**(ell+2*K)/(factorial(K)*factorial(ell+K)*D)
    ratio=x*x/((K+1)*(ell+K+1))
    tail=first/(1-ratio)
    return (val-tail,val+tail)


def _mul(A,B):
    z=tuple(x*y for x in A for y in B)
    return (min(z),max(z))


def intensity_even_mode(n,t,r,k=1,*,band=3,K=24):
    """Rigorous interval for true real coefficient [I_r]_(2kn), phase 0.
    
    Does not use shape derivatives. Increase band and K if interval width
    obscures the sign. k>=1 and band>=1, with simple universal tail.
    """
    t,r=_args(n,t,r)
    if type(k) is not int or k<1 or type(band) is not int or band<1:
        raise ValueError("positive intensity mode and truncation band")
    D=[fourier_radius_mode(n,t,r,j,K) for j in range(band+1)]
    lo,hi=F(0),F(0)
    for j in range(-band,band+1):
        h=j-2*k
        if abs(h)>band:
            continue
        A,B=_mul(D[abs(j)],D[abs(h)])
        s=((abs(h)-abs(j))*n)%4
        if s==2:
            A,B=-B,-A
        else:
            assert s==0
        lo+=A;hi+=B
    x=r*(1+t)/2
    ell=(band+1)*n
    Bmax=(1+t)**2/(2*(1-x*x))
    T=2*Bmax*x**ell/(factorial(ell)*(1-x/(ell+1)))
    U=sum(max(map(abs,z))*(1 if j==0 else 2) for j,z in enumerate(D))
    err=T*(2*U+T)
    return lo-err,hi+err


def coeff_tail(n,t,r):
    """Upper bound of the weighted Fourier l1 norm of actual |j|>=2 Y tail."""
    t,r=_args(n,t,r)
    x=r*(1+t)/2
    ell=2*n
    ratio=x*F((ell+2)**2,(ell+1)**3)
    return 2*t*t*(ell+1)**2*x**ell/(factorial(ell)*(1-ratio))


def phase_blind_bound(n,t,r):
    """Uniform intensity discrepancy for any phases, entire closed ball |xi|<=r.
    
    Works for actual convex bodies. The bound ignores the phase separation;
    it upper-bounds even pairs as far apart as the quadrature phase pair.
    """
    t,r=_args(n,t,r)
    x=r*(1+t)/2
    u=t*(1+t)*x**n/factorial(n)
    M=(1+t)**2/2+4*u
    S=coeff_tail(n,t,r)
    return 4*u*u+2*(2*M*S+S*S)


def hidden_mode(radius,noise,amplitude_scale=F(1,16),power=2,cap=1000):
    """First odd n with certified full-ball diameter <= 2 noise.
    
    The Sobolev-style envelope here is t=A/n**power with integer power>=2.
    Returns an explicit nonlinear indistinguishable pair, not an upper
    error bar for all convex shapes.
    """
    radius,noise,A=F(radius),F(noise),F(amplitude_scale)
    if not 0<noise or not 0<A<=F(1,16) or type(power) is not int or power<2:
        raise ValueError("positive noise, 0<A<=1/16 and integer power>=2")
    for n in range(3,cap+1,2):
        t=A/n**power
        b=phase_blind_bound(n,t,radius)
        if b<=2*noise:
            return n,t,b
    return None


if __name__=="__main__":
    n,t,b=hidden_mode(1,F(1,10**30))
    lo,hi=intensity_even_mode(n,t,1)
    print("hidden order",n,"amplitude",t,"true intensity diameter <=",float(b))
    print("real calibrated coefficient in",float(lo),float(hi))

"""A310: leading angular powers on a disk-calibrated Fourier intensity ring.

Standard library. The truncated Laurent/Taylor operations are exact
algebraically, with floating Bessel/arithmetic approximations in this file.
They are not a certified zero finder or a nonlinear noisy inverse.
"""
from cmath import sqrt
from math import pi


def bessel(n,r):
    if type(n) is not int or n<0 or not 0<r<=4:
        raise ValueError("requires nonnegative integer order and 0<r<=4")
    v=1.
    for k in range(1,n+1):
        v*=r/(2*k)
    out=v
    for k in range(1,120):
        v*=-(r*r)/(4*k*(n+k))
        out+=v
        if abs(v)<=max(abs(out),1e-300)*1e-17:
            break
    return out


def dark_root():
    a,b=3.8,3.9
    for _ in range(53):
        c=(a+b)/2
        if bessel(1,c)>0:
            a=c
        else:
            b=c
    return (a+b)/2


def _parameters(m,j):
    if type(m) is not int or m<3 or not m%2 or type(j) is not int or j<1:
        raise ValueError("odd m>=3 and number j>=1 of allowed even modes")


def degree_and_angles(m,j):
    """Sharp exponent denominator and one sufficient exact-sector grid."""
    _parameters(m,j)
    count=2*j+5
    return 2*j+4,tuple(pi*k/(m*count) for k in range(count))


def _L(k,r):
    return (-1j)**(abs(k)%4)*bessel(abs(k),r)


def _convolve_add(dst,s,t,amplitude=1):
    for i,u in s.items():
        for j,v in t.items():
            dst[i+j]=dst.get(i+j,0)+amplitude*u*v


def fourier_taylor(m,r,support,nmax):
    """Y along pure holomorphic support 1+sum(s[d]*z**d*exp(i*d*m*theta)).
    
    Return y[n] multiplying z**n*exp(i*n*m*theta). No real-body
    quadrature here: integrate the Laurent powers individually by Bessel.
    """
    if m<1 or not 0<r<=4 or nmax<0 or any(k<=0 for k in support):
        raise ValueError("positive m/support orders, nonnegative truncation")
    g={}
    c={}
    for k,v in support.items():
        l=m*k
        g[k]={1:-1j*r*(1-l)*v/2,-1:-1j*r*(1+l)*v/2}
        c[k]=(1-l*l)*v
    H=[{0:1.}]
    residual=[{}]
    for n in range(1,nmax+1):
        out={}
        for k,t in g.items():
            if k<n:
                _convolve_add(out,t,H[n-k],k/n)
        residual.append(out.copy())
        for k,v in g.get(n,{}).items():
            out[k]=out.get(k,0)+v
        H.append(out)
    y=[bessel(1,r)/r]
    for n in range(1,nmax+1):
        o=residual[n].copy()
        for k,v in c.items():
            if k<n:
                for u,w in H[n-k].items():
                    o[u]=o.get(u,0)+v*w
        yn=(1j/(2*r))*sum(v*(_L(n*m+k+1,r)+_L(n*m+k-1,r))
                            for k,v in o.items())
        y.append(yn+_L(n*m,r)*support.get(n,0))
    return tuple(y)


def intensity_taylor(y):
    """I(z)=Y(z)Y(-z) on the m-odd pure holomorphic germ."""
    return tuple(sum((-1)**k*y[n-k]*y[k] for k in range(n+1))
                 for n in range(len(y)))


def calibrated_leading(m,j,r):
    """Return pure compensation b, complex Fourier y and leading C_p,C_{p+1}.
    
    Exact nonvanishing is mathematical near dark radius (excluding the
    root itself); finite-precision values at general r are diagnostic.
    """
    _parameters(m,j)
    a=bessel(1,r)/r
    if abs(a)<1e-15:
        raise ValueError("at or too close to the dark root for this numerical series")
    b={1:1.}
    for i in range(1,j+1):
        n=2*i
        y=fourier_taylor(m,r,b,n)
        slope=2*a*_L(n*m,r)
        if abs(slope)<1e-290:
            raise ValueError("compensating linear multiplier is zero or underflowed")
        b[n]=-(intensity_taylor(y)[n]/slope).real
    y=fourier_taylor(m,r,b,2*j+4)
    I=intensity_taylor(y)
    return {"a":a,"compensation":b,"Y":y,"I":I,
            "leading":(I[-3].real,I[-1].real)}


def dark_limit(m,j):
    """Analytic limits of the scaled first two missing-mode coefficients.

    First scales by a**(2*j); second by a**(2*j+2) for j>=2,
    or a**3 for the special j=1. Outputs are floating approximations
    of these nonzero constants, not interval bounds.
    """
    _parameters(m,j)
    r=dark_root()
    y1=_L(m,r)
    d={1:(y1*y1).real/2}
    for k in range(2,j+1):
        d[k]=-.5*sum(d[i]*d[k-i] for i in range(1,k))
    def old_sum(l):
        return sum(d[i]*d.get(l-i,0) for i in d)
    if j>=2:
        return (2*j,2*j+2), (old_sum(j+1),old_sum(j+2))
    alpha=_L(2*m,r).real
    D2=(2*m+1)**2*bessel(4*m,r)-r*bessel(4*m+1,r)
    return (2,3), (d[1]**2, D2*d[1]**3/alpha**2)


def from_leading_pair(j,coefficients,observations,*,floor=0.):
    """Divide calibrated q**(j+2) by q**(j+1), return either sqrt(q).
    
    For leading jets or as a diagnostic seed only; no noise guarantee from
    bare division. Use floor to avoid numerical division by small samples.
    """
    if j<1 or floor<0:
        raise ValueError("require j>=1, floor>=0")
    u,v=coefficients
    a,b=observations
    if not u or not v or abs(a)<=floor:
        return None
    return sqrt((b/v)/(a/u))


if __name__=="__main__":
    print(degree_and_angles(3,1))
    print(calibrated_leading(3,1,3.83)["leading"],dark_limit(3,1))

"""A363: symmetric square torus axial/diagonal effective resistance inverse.
Only the 2-orbit square torus, N>=5. Floating-point evaluation of exact sums;
do not use rounding ties as certified open/closed decisions.
"""
from functools import lru_cache
from math import cos,pi,fsum,log,exp

@lru_cache(maxsize=12)
def modes(n):
    """(B/A, multiplicity), omit zero-translation mode."""
    if n<5 or not isinstance(n,int):
        raise ValueError("N>=5 integer required")
    half=n//2
    cs=[cos(2*pi*i/n) for i in range(half+1)]
    cs[0]=1.
    if not n%2:
        cs[-1]=-1.
    ms=[1 if i==0 or 2*i==n else 2 for i in range(half+1)]
    return tuple(((1-a*b)/(1-(a+b)/2),ms[i]*ms[j])
                 for i,a in enumerate(cs) for j,b in enumerate(cs) if i or j)

def sums(n,r,omit_parity=False):
    """Return Fourier S,T for r=a/d; omitting the parity-zero mode is diagnostic."""
    if r<0:
        raise ValueError("negative ratio")
    if r==0 and n%2==0 and not omit_parity:
        return float("inf"),1-2/n**2
    Q=modes(n)
    A=fsum(w/(r+x) for x,w in Q if x or not omit_parity)/n**2
    B=fsum(w*x/(r+x) for x,w in Q if x)/n**2
    return A,B

def measured(n,a,d):
    """Two actual effective resistances on an electrically connected torus."""
    if min(a,d)<0 or not (a or d) or (not a and n%2==0):
        raise ValueError("negative or disconnected")
    if not d:
        return (1-1/n**2)/(2*a),fsum(w*q for q,w in modes(n))/(2*a*n**2)
    A,B=sums(n,a/d)
    return A/(2*d),B/(2*d)

def thresholds(n):
    m=1-1/n**2
    lo=m/(fsum(w*q for q,w in modes(n))/n**2)
    if not n%2:
        return lo,float("inf")
    A,B=sums(n,0)
    return lo,A/B

def fit(n,ell,steps=65):
    """Target diag=1; ell is target axial ER. Return (axial, diagonal, status)."""
    if ell<=0:
        raise ValueError("positive axial target required")
    L,H=thresholds(n)
    m=1-1/n**2
    if ell<=L:
        return m/(2*ell),0.,"diagonal open"
    if ell>=H and n%2:
        return 0.,m/2,"axis open"
    def T(r):
        A,B=sums(n,r)
        return A/B
    l,h=-1.,1.
    while T(exp(l))<=ell:
        l*=2
        if l<-700:
            raise ArithmeticError("float range too small near opening")
    while T(exp(h))>ell:
        h*=2
        if h>700:
            raise ArithmeticError("float range too large near opening")
    for _ in range(steps):
        b=(l+h)/2
        if T(exp(b))>ell:
            l=b
        else:
            h=b
    r=exp((l+h)/2)
    z=sums(n,r)[1]/2
    return r*z,z,"both active"

def offset(n,x):
    """Finite estimate for F_parity(x); at even zero returns off-mode baseline."""
    if x<0:
        raise ValueError("negative mass")
    A,B=sums(n,x/n**2,omit_parity=(x==0 and n%2==0))
    return A-(2/pi)*log(n)

def mass_difference(x,half,M=100):
    """Difference F(x)-F_off(0); square cutoff; even zero pole added explicitly.
    The omitted summable tail is O(x/M^2); output is not a certified enclosure.
    """
    if x<0 or M<2 or (not half and x==0):
        raise ValueError("x>=0 (even x>0), M>=2 required")
    e=.5 if half else 0.
    terms=[]
    for i in range(-M,M+1):
        for j in range(-M,M+1):
            Q=pi*pi*((i+e)**2+(j+e)**2)
            if Q:
                terms.append(-x/(Q*(Q+x)))
    return fsum(terms)+(0 if half else 1/x)

if __name__=="__main__":
    for n in (80,81,320,321):
        print(n,"base",offset(n,0),"critical F(1)",offset(n,1),
              "supercritical",fit(n,.9*log(n)))

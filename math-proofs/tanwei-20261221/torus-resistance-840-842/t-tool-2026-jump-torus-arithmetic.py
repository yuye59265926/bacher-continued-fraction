"""A365: square torus of weak unit jumps and strong m-step jumps.
m>=2, N>=2m+1. Floating evaluation of exact Fourier sums, not tie certification.
"""
from functools import lru_cache
from math import pi,cos,log,exp,gcd,fsum,sin

@lru_cache(maxsize=12)
def modes(n,m):
    if not isinstance(n,int) or not isinstance(m,int) or not 2<=m or n<2*m+1:
        raise ValueError("require m>=2, N>=2m+1")
    h=n//2
    u=[4*sin(pi*j/n)**2 for j in range(h+1)]
    z=[4*sin(pi*((m*j)%n)/n)**2 for j in range(h+1)]
    mul=[1 if j==0 or 2*j==n else 2 for j in range(h+1)]
    return tuple(((z[i]+z[j])/(u[i]+u[j]),mul[i]*mul[j])
                 for i in range(h+1) for j in range(h+1) if i or j)

def sums(n,m,r,omit=False):
    if r<0:
        raise ValueError("negative")
    g=gcd(n,m)
    if not r and g>1 and not omit:
        return float("inf"),1-(g/n)**2
    Q=modes(n,m)
    A=fsum(w/(r+b) for b,w in Q if b or not omit)/n**2
    B=fsum(w*b/(r+b) for b,w in Q if b)/n**2
    return A,B

def measured(n,m,a,d):
    if min(a,d)<0 or not (a or d) or (not a and gcd(n,m)>1):
        raise ValueError("negative or disconnected")
    if not d:
        return (1-1/n**2)/(2*a),fsum(q*w for q,w in modes(n,m))/(2*a*n**2)
    U,V=sums(n,m,a/d)
    return U/(2*d),V/(2*d)

def fit(n,m,L):
    """Target strong=1, target weak=L. Return (a,d,status)."""
    if L<=0:
        raise ValueError("target must be positive")
    k=1-1/n**2
    lower=k/(fsum(b*w for b,w in modes(n,m))/n**2)
    if L<=lower:
        return k/(2*L),0.,"strong open"
    if gcd(n,m)==1:
        A,B=sums(n,m,0)
        if L>=A/B:
            return 0.,k/2,"weak open"
    def U(r):
        A,B=sums(n,m,r)
        return A/B
    a,b=-1.,1.
    while U(exp(a))<=L:
        a*=2
        if a<-700:
            raise ArithmeticError("too close to opening for float")
    while U(exp(b))>L:
        b*=2
        if b>700:
            raise ArithmeticError("outside float range")
    for _ in range(60):
        t=(a+b)/2
        if U(exp(t))>L:
            a=t
        else:
            b=t
    r=exp((a+b)/2)
    d=sums(n,m,r)[1]/2
    return r*d,d,"both"

def prefactor(m):
    """K_m in r~K_m exp(-pi*u)N^(-pi*tau) below the logarithmic threshold."""
    if m<2:
        raise ValueError("m>=2")
    C=fsum(A*log(32/A)
            for i in range(m) for j in range(m) if i or j
            for A in [4*(sin(pi*i/m)**2+sin(pi*j/m)**2)])
    return exp(C/(4*m*m))

def offset(n,m,x=0):
    """Off-pole baseline at x=0; finite F_a(x) approximation for x>0."""
    A,B=sums(n,m,x/n**2,omit=(x==0))
    return A-2/pi*log(n)

def _center(k,m):
    return (k+m//2)%m-m//2

def critical_difference(m,a,x,box=55):
    """F_a(x)-C_a cut to centered square for each soft mode, with exact pole count.
    Absolutely summable differences, truncation O_m(x/box^2). Float output.
    """
    if m<2 or box<2 or x<0 or (x==0 and gcd(m,a)>1):
        raise ValueError("invalid mass or size")
    q=4*pi*pi*m*m
    def terms():
        for j in range(m):
            for k in range(m):
                if not(j or k):
                    continue
                h,l=_center(a*j,m)/m,_center(a*k,m)/m
                A=4*(sin(pi*j/m)**2+sin(pi*k/m)**2)
                for u in range(-box,box+1):
                    for v in range(-box,box+1):
                        z=q*((u+h)**2+(v+l)**2)/A
                        if z:
                            yield -x/(z*(z+x))
                        else:
                            yield 1/x
    return fsum(terms())

def gap5(rows=48):
    """C_(N mod 5=1) minus C_(N mod 5=2): negative row sum and analytic tail bound."""
    if not isinstance(rows,int) or rows<1:
        raise ValueError("positive cutoff")
    w=2*pi/5
    c1,c2=cos(w),cos(2*w)
    terms=[pi*pi*(1/sin(w)**2-1/sin(w/2)**2)]
    for j in range(1,rows+1):
        y=j/5
        v=exp(-2*pi*y)
        x,y2=1-2*v*c1+v*v,1-2*v*c2+v*v
        terms.append((2*pi/y)*(1-v*v)*2*v*(c2-c1)/(x*y2))
    from math import sqrt
    scale=sqrt(5)/(25*pi*pi)
    t=exp(-w*(rows+1))
    tail=scale*(20*pi*(c1-c2)/(rows+1))*t/((1-exp(-w))*(1-t)**4)
    return scale*fsum(terms),tail

if __name__=="__main__":
    print("m=5 C1-C2:",gap5())
    for n in (301,302,305):
        print(n,"baseline",offset(n,5),"prefactor",prefactor(5))

"""A366: axial macroscopic torus Green profile and equality-resolved jump inverse.
Fixed m>=2, gcd(N,m)=1 for opening tools. Standard library.
Floating implementation of exact expressions, not an interval arithmetic engine.
"""
from math import pi,sin,cos,log,exp,expm1,sqrt,tanh,asinh,sinh,gcd,fsum

EULER=0.577215664901532860606512090082402431
C_AXIS=(EULER+log(sqrt(2)/pi))/pi

def row_resistance(n,k):
    """Exact formula in 1D summation for unit square torus R((0,0),(k,0)).
    Explicitly stable uses 1-cos via 2*sin^2.
    """
    if n<3 or not 0<=k<n:
        raise ValueError("N>=3 and a mesh displacement required")
    def terms():
        for j in range(1,n//2+1):
            g=2*asinh(sin(pi*j/n))
            count=1 if 2*j==n else 2
            yield count*2*sin(pi*((j*k)%n)/n)**2/(sinh(g)*tanh(n*g/2))
    return fsum(terms())/n

def macro(q,cut=35):
    """F(q) and F'(q), where R=(log N)/pi+C_AXIS+F(k/N)+O(N^-2).
    Series truncated at cut; Fourier coefficients of the correction decay exponentially.
    """
    if not 0<q<1 or cut<1:
        raise ValueError("q interior, cut positive")
    a=[];b=[]
    for j in range(1,cut+1):
        ell=2/expm1(2*pi*j)
        a.append(2*sin(pi*j*q)**2*ell/j)
        b.append(sin(2*pi*j*q)*ell)
    return (log(2*sin(pi*q))/pi+fsum(a)/pi,
            cos(pi*q)/sin(pi*q)+2*fsum(b))

def profile(m,residue):
    """h/m, C_res, D_res; U_N(0)=2/pi*logN+C_res+D_res/N+..."""
    if m<2 or gcd(residue,m)!=1:
        raise ValueError("requires m>=2 and a coprime residue")
    h=(-pow(residue,-1,m))%m
    q=h/m
    F,F1=macro(q)
    D=0. if 2*h==m else 2*F1/m
    return q,2*(C_AXIS+F),D

def opening_threshold(n,m):
    """Actual weak resistance with strong target 1, before opening in a coprime torus."""
    if n<2*m+1 or m<2 or gcd(n,m)!=1:
        raise ValueError("N>2m, m>=2 and coprime required")
    k=pow(m,-1,n)
    return 2*row_resistance(n,k)/(1-1/n**2)

def critical_derivative(m,a,box=70):
    """J_a and an analytic bound on omitted positive tail (not floating rounding)."""
    if m<2 or gcd(m,a)!=1 or box<2:
        raise ValueError("m>=2, coprime residue, box>=2")
    def center(j):
        return (j+m//2)%m-m//2
    shape=[(center(a*j)/m,center(a*k)/m,
            (sin(pi*j/m)**2+sin(pi*k/m)**2)/(pi*pi*m*m))
           for j in range(m) for k in range(m) if j or k]
    def terms():
        for v,w,W in shape:
            for j in range(-box,box+1):
                for k in range(-box,box+1):
                    Q=(j+v)**2+(k+w)**2
                    yield (W/Q)**2
    tail=8*sum(W*W for _,_,W in shape)/(box-.5)**2
    return fsum(terms()),tail

def window(m,residue):
    """Leading r coefficient at L=2/pi log N+C_res when D_res>0,
    and logN/N^4 coefficient when intentionally also subtracting D_res/N.
    """
    q,C,D=profile(m,residue)
    J,tail=critical_derivative(m,residue)
    return dict(q=q,C=C,D=D,J=J,J_tail=tail,
                power3_coeff=max(D,0)/J,log_power4_coeff=2/(pi*J))

if __name__=="__main__":
    for a in (1,4):
        print("m=5, N mod 5",a,window(5,a))

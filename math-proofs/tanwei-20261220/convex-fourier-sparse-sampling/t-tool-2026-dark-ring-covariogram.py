"""A307: planar two-ring covariogram probes near the disk.
Standard library. Floating quadrature/jet demonstration, not a certified
nonlinear inverse solver. Fourier convention exp(-i xi dot x).
"""
from cmath import exp, sqrt
from math import pi,cos,sin,factorial

TAU=2*pi


def bessel(order,x):
    if not 0<=order<=100 or not 0<=x<=4:
        raise ValueError("series implementation range")
    term=(x/2)**order/factorial(order)
    z=term
    for i in range(1,120):
        term*=-(x*x/4)/(i*(i+order))
        z+=term
        if abs(term) <= max(1e-300,abs(z))*2e-17:
            break
    return z


def dark_ring():
    """Floating approximation of the labelled first positive zero of J_1."""
    a,b=3.8,3.9
    for _ in range(54):
        mid=(a+b)/2
        if bessel(1,mid)>0:
            a=mid
        else:
            b=mid
    return (a+b)/2


def disk_fourier(r):
    return TAU*bessel(1,r)/r if r else pi


def samples(M):
    if M<1:
        raise ValueError("positive sample count")
    return tuple(pi*j/M for j in range(M))


def pair(c,s):
    c=tuple(map(float,c));s=tuple(map(float,s))
    if len(c)!=len(s) or not c or s[0]:
        raise ValueError("matching arrays with s[0]=0")
    return c,s


def trig(c,s,theta):
    return sum(x*cos(i*theta)+y*sin(i*theta) for i,(x,y) in enumerate(zip(c,s)))


def linear_fourier(c,s,r,theta):
    c,s=pair(c,s)
    return TAU*sum((-1j)**i*bessel(i,r)*(x*cos(i*theta)+y*sin(i*theta))
                   for i,(x,y) in enumerate(zip(c,s)))


def jets(c,s):
    """Exact-form floating first/second scaled jet samples for h=1+eps*f."""
    c,s=pair(c,s)
    N=len(c)-1
    X=samples(2*(N//2)+1)
    Y=samples(2*N+1)
    r0=dark_ring()
    return (tuple(2*disk_fourier(1)*linear_fourier(c,s,1,t).real for t in X),
            tuple(abs(linear_fourier(c,s,r0,t))**2 for t in Y))


def fourier_mode(vals,k):
    return sum(v*exp(-2j*pi*k*j/len(vals)) for j,v in enumerate(vals))/len(vals)


def even_response(N,low):
    """Inverse of the light-ring differential on the gauge-fixed even space."""
    if N<1 or len(low)!=2*(N//2)+1:
        raise ValueError("wrong light sample size")
    c=[0.]*(N+1);s=[0.]*(N+1)
    for n in range(0,N+1,2):
        v=fourier_mode(low,n//2)
        mul=2*disk_fourier(1)*TAU*((-1j)**n).real*bessel(n,1)
        c[n]=(1 if not n else 2)*v.real/mul
        s[n]=-2*v.imag/mul if n else 0.
    return c,s


def recover_jets(N,low,high,tol=1e-12):
    """Near-exact jet demo; explicit cutoff and square residual, mod sign/translation."""
    if len(high)!=2*N+1:
        raise ValueError("wrong dark sample size")
    c,s=even_response(N,low)
    r=dark_ring();Y=samples(len(high))
    vals=[v-linear_fourier(c,s,r,t).real**2 for v,t in zip(high,Y)]
    q=[fourier_mode(vals,k) for k in range(N+1)]
    n=next((i for i in range(N,0,-1) if abs(q[i])>tol),0)
    if n:
        if n%2==0:
            raise ValueError("no compatible resolved odd square at chosen tolerance")
        coeff={n:sqrt(q[n])}
        for k in range(n-2,0,-2):
            rhs=q[(n+k)//2]-sum(v*coeff.get(n+k-j,0.)
                                 for j,v in coeff.items() if j<n)
            coeff[k]=rhs/(2*coeff[n])
        for k,z in coeff.items():
            mult=TAU*((-1j)**k).imag*bessel(k,r)
            if k!=1:
                c[k]=2*z.real/mult;s[k]=-2*z.imag/mult
    pred=jets(c,s)[1]
    return tuple(c),tuple(s),max(abs(a-b) for a,b in zip(pred,high))


def _geometry(c,s,nquad):
    c,s=pair(c,s)
    out=[]
    for j in range(nquad):
        t=TAU*j/nquad
        u,v=cos(t),sin(t)
        h,hd,curv=1.,0.,1.
        for k,(a,b) in enumerate(zip(c,s)):
            y=a*cos(k*t)+b*sin(k*t)
            h+=y
            hd+=k*(-a*sin(k*t)+b*cos(k*t))
            curv+=(1-k*k)*y
        if h<=0 or curv<=0:
            raise ValueError("sampled support is outside the strict convex window")
        out.append((u,v,h*u-hd*v,h*v+hd*u,curv))
    return out


def intensities(c,s,r,theta,nquad=768):
    """Boundary divergence quadrature for actual intensities of h=1+f."""
    if r<=0:
        raise ValueError("positive radius")
    G=_geometry(c,s,nquad)
    out=[]
    for a in theta:
        u,v=cos(a),sin(a)
        z=sum(exp(-1j*r*(u*x+v*y))*(u*b+v*d)*curv
              for b,d,x,y,curv in G)
        out.append(abs((TAU/nquad/r)*z)**2)
    return tuple(out)


def ring_data(c,s,nquad=768):
    """The finite intensity observation map of the nonlinear theorem."""
    N=len(c)-1
    return (intensities(c,s,1,samples(2*(N//2)+1),nquad),
            intensities(c,s,dark_ring(),samples(2*N+1),nquad))


def match_light_baseline(odd_c,odd_s,nquad=768,tol=1e-12,iterations=30):
    """Local numerical witness that the finite light grid alone is ambiguous."""
    c,s=map(list,pair(odd_c,odd_s))
    N=len(c)-1
    if N<3 or any(c[i] or s[i] for i in range(0,N+1,2)) or c[1] or s[1]:
        raise ValueError("provide only odd modes >1")
    X=samples(2*(N//2)+1)
    target=disk_fourier(1)**2
    for _ in range(iterations):
        error=tuple(target-y for y in intensities(c,s,1,X,nquad))
        if max(map(abs,error))<tol:
            return tuple(c),tuple(s)
        dc,ds=even_response(N,error)
        for i in range(0,N+1,2):
            c[i]+=dc[i];s[i]+=ds[i]
    raise RuntimeError("light-ring demonstration failed to converge")

"""A364: one-axis opening cutoff for the square torus, common diagonal target=1.
N>=5, minimum axial target >4 for the inverse cutoff interface.
Fourier evaluations are floats; exact assertions at a rounding tie require proof.
"""
from functools import lru_cache
from math import cos,pi,fsum,exp

@lru_cache(maxsize=8)
def modes(n):
    if not isinstance(n,int) or n<5:
        raise ValueError("integer N>=5")
    h=n//2
    co=[cos(2*pi*i/n) for i in range(h+1)]
    co[0]=1.0
    if n%2==0:
        co[-1]=-1.0
    mul=[1 if i==0 or 2*i==n else 2 for i in range(h+1)]
    return tuple((2*(1-x),2*(1-y),4*(1-x*y),mul[i]*mul[j])
                 for i,x in enumerate(co) for j,y in enumerate(co) if i or j)

def normalized(n,ux,uy):
    """Return (X,Y,B), Fourier numerators Ax,Ay,B with d set to 1."""
    if min(ux,uy)<0 or (n%2==0 and not (ux or uy)):
        raise ValueError("disconnected or negative")
    rows=[(ax,ay,b,w/(b+ux*ax+uy*ay)) for ax,ay,b,w in modes(n)]
    S=1/n**2
    return (S*fsum(a*w for a,c,b,w in rows),S*fsum(c*w for a,c,b,w in rows),
            S*fsum(b*w for a,c,b,w in rows))

def actual(n,a,b,d):
    if d<=0:
        raise ValueError("tool expects positive common diagonal conductance")
    X,Y,B=normalized(n,a/d,b/d)
    return X/d,Y/d,B/(2*d)

def response_kernel(n,rho,xi):
    """J_N for the signed axis difference; excludes true zero parity mode."""
    if rho<0 or not -1<=xi<=1:
        raise ValueError("bad split")
    def terms():
        for ax,ay,B,m in modes(n):
            if not B:
                continue
            delta=ax-ay
            h=B+rho*(ax+ay)
            e=rho*xi*delta
            yield m*delta*delta/((h+e)*(h-e))
    return fsum(terms())/n**2

def difference(n,a,b,d):
    """R_y-R_x, evaluated without subtracting two large nearly equal numbers."""
    r=(a+b)/(2*d)
    z=(a-b)/(a+b) if a+b else 0.
    return r*z*response_kernel(n,r,z)/d

def _solve(function,goal):
    lo,hi=-1.,1.
    while function(exp(lo))<=goal:
        lo*=2
        if lo<-700:
            raise ArithmeticError("too close to exact opening in float")
    while function(exp(hi))>goal:
        hi*=2
        if hi>700:
            raise ArithmeticError("ratio outside float range")
    for _ in range(59):
        mid=(lo+hi)/2
        if function(exp(mid))>goal:
            lo=mid
        else:
            hi=mid
    return exp((lo+hi)/2)

def cutoff(n,L):
    """For L=min axial targets >4, strong-x-only solution and weak-axis cutoff.
    Return (a,d,Delta,all_axes_open). If not all open, b opens iff ell_y-L>=Delta.
    In the both-active region this does not calculate the finite two-axis weights.
    """
    if L<=4:
        raise ValueError("L must exceed 4 for this cutoff")
    if n%2:
        S,_,B=normalized(n,0,0)
        if L>=2*S/B:
            return 0.,B/2,0.,True
    def fx(u):
        X,Y,B=normalized(n,u,0)
        return 2*X/B
    u=_solve(fx,L)
    X,Y,B=normalized(n,u,0)
    d=B/2
    return u*d,d,difference(n,u*d,0,d),False

def symmetric_ratio(n,L):
    """rho0 from equal axis targets L>4, or zero if both open in an odd torus."""
    if L<=4:
        raise ValueError("L must exceed 4")
    if n%2:
        X,Y,B=normalized(n,0,0)
        if L>=2*X/B:
            return 0.
    def fun(u):
        X,Y,B=normalized(n,u,u)
        return (X+Y)/B
    return _solve(fun,L)

if __name__=="__main__":
    from math import log
    for n in (160,161,320,321):
        L=.9*log(n)
        p=symmetric_ratio(n,L)
        a,d,cut,opened=cutoff(n,L)
        print(n, p, a, cut, opened, "normalized cutoff", cut/p if p else None)

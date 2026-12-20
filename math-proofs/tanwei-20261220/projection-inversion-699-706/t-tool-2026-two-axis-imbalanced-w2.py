"""Sharp W2 inverse with two planar unit projections and two weighted atoms.

q,r are the smaller atom masses, in [0,1/2]; one zero denotes a Dirac.
c is the (absolute) cosine between distinct unit axes, 0 <= c < 1.
condition_squared(q,r,c) is sharp for fixed masses.
uniform_squared(gap,c) is sharp when at least one law has mass gap >= gap.
witness(...) returns attaining laws in the two projection coordinates,
with the physical Euclidean metric returned by metric(c); see to_physical.
Standard library only. Floating-point, not a certified enclosure.
"""
from dataclasses import dataclass
from math import hypot, inf, sqrt


def _validate(q,r,c):
    q,r=sorted((float(q),float(r)))
    c=abs(float(c))
    if not (0<=q<=r<=0.5 and 0<=c<1):
        raise ValueError("need smaller masses in [0,1/2] and |cos angle|<1")
    return q,r,c


def metric(c):
    if not 0<=c<1:
        raise ValueError("c must satisfy 0<=c<1")
    s=(1-c)*(1+c)
    return ((1/s,-c/s),(-c/s,1/s))


def to_physical(z,c):
    return (z[0],(z[1]-c*z[0])/sqrt((1-c)*(1+c)))


def _eigen(d,e,c):
    """Top eigenpair of D^(-1/2) M D^(-1/2), then lift back to D-unit."""
    x,y=1/d,1/e
    off=-c*sqrt(x)*sqrt(y)
    delta=hypot(x-y,2*off)
    lam=(x+y+delta)/2
    if off==0:
        w=(1,0) if x>=y else (0,1)
    else:
        p=(lam-y,off) if x>=y else (off,lam-x)
        n=hypot(*p)
        w=(p[0]/n,p[1]/n)
    return lam/((1-c)*(1+c)),(w[0]/sqrt(d),w[1]/sqrt(e))


def uniform_squared(gap,c):
    """Sharp uniform C² over pairs with max mass gap at least gap."""
    c=abs(float(c))
    gap=float(gap)
    if not (0<=gap<=1 and c<1):
        raise ValueError("need gap in [0,1] and |cos angle|<1")
    if gap==0:
        return inf
    if gap==1:
        return 1/(1-c)
    return _eigen(1,gap/(1+gap),c)[0]


def _unequal(q,r,c):
    da=(q*(1-r))/((1-q)*r)
    db=(q*r)/((1-q)*(1-r))
    a,b=sqrt(da),sqrt(db)
    ma=(r-q)/((1-q)*r*(1+a))
    mb=(1-q-r)/((1-q)*(1-r)*(1+b))
    A,u=_eigen(ma,1+b,c)
    B,v=_eigen(1+a,mb,c)
    R=(A-B)/(A+B)
    if R<=-b:
        val,wu,wv=(1-b)*B,0.,1.
    elif R>=a:
        val,wu,wv=(1-a)*A,1.,0.
    else:
        val,wu,wv=2*A*(B/(A+B)),B/(A+B),A/(A+B)
    return val,wu,wv,u,v


def condition_squared(q,r,c):
    q,r,c=_validate(q,r,c)
    if q==0:
        return 1/(1-c)
    if q==r:
        return uniform_squared(1-2*q,c)
    return max(1/(1-c),_unequal(q,r,c)[0])


@dataclass(frozen=True)
class Extremizer:
    q: float
    r: float
    x: tuple
    y: tuple
    expected_squared_ratio: float

    def physical(self,c):
        c=abs(c)
        return ([to_physical(z,c) for z in self.x],
                [to_physical(z,c) for z in self.y])


def witness(q,r,c):
    """Return achieving pair, in projection coordinates; masses (q,1-q),(r,1-r)."""
    requested=(float(q),float(r))
    q,r,c=_validate(q,r,c)
    H=1/(1-c)
    h=(0.,0.)
    U=V=(0.,0.)
    def norm2(z):
        return ((z[0]-c*z[1])**2+(1-c)*(1+c)*z[1]**2)/((1-c)*(1+c))
    if q==r==0.5:
        # Exact floating-point projection cancellation, without reconstituting
        # the matching through square roots.
        return Extremizer(q,r,((1.,1.),(-1.,-1.)),((1.,-1.),(-1.,1.)),inf)
    if q==0:
        # Ambient and projected couplings are unique; make all errors collinear.
        X=((0.,0.),(0.,0.))
        Y=((1.,-1.),(-2.,2.))
        return Extremizer(requested[0],requested[1],
                          X if requested[0]==q else Y,
                          Y if requested[0]==q else X,H)
    if q==r:
        A,v=_eigen(2.,(1-2*q)/(1-q),c)
        val=2*A
        V=v
        U=(2*max(abs(V[0]),sqrt(norm2(V))*sqrt((1-c)*(1+c)))+1.,0.)
    else:
        val,wu,wv,u,v=_unequal(q,r,c)
        if H>=val:
            val=H
            h=(1.,-1.)
        else:
            U=tuple(t*sqrt(wu) for t in u)
            V=tuple(t*sqrt(wv) for t in v)
    qscale=sqrt(2*q*(1-q))
    rscale=sqrt(2*r*(1-r))
    x=tuple((a+b)/qscale for a,b in zip(U,V))
    y=tuple((a-b)/rscale for a,b in zip(U,V))
    X=(tuple(h[i]+(1-q)*x[i] for i in range(2)),
       tuple(h[i]-q*x[i] for i in range(2)))
    Y=(tuple((1-r)*z for z in y),tuple(-r*z for z in y))
    return Extremizer(requested[0],requested[1],
                      X if requested[0]==q else Y,
                      Y if requested[0]==q else X,val)


if __name__=="__main__":
    q,r,c=.2,.2,.5
    print("mass gap .6, 60 degree axes, sharp C =",sqrt(condition_squared(q,r,c)))
    print("attaining pair in two projection coordinates:",witness(q,r,c))

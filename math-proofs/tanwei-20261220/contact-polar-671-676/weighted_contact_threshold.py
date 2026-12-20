"""A195 exact weighted rank-one contact thresholds and model coefficients."""
from fractions import Fraction as Q

def weighted_regime(r,e=None):
    """Return exact exponents. e=None denotes no axis term at relevant order."""
    if not isinstance(r,int) or r<2:
        raise ValueError("need finite convex type 2r >=4")
    if e is not None and (not isinstance(e,int) or e<0 or e%2):
        raise ValueError("an analytic nonnegative axis germ has an even leading order")
    fast=Q(3*r-1,2*r)
    if e is None or e>2*r-2:
        result=("quadratic-axis baseline",)
    elif e==2*r-2:
        result=("axis-growth","quadratic-axis baseline")
    else:
        return {"pure":fast,"auxiliary":Q(r+1+e,2*r),"sources":("axis-growth",)}
    return {"pure":fast,"auxiliary":fast,"sources":result}

def exact_power_components(r,q,C_shell,C_aux,mu):
    """For F=x^2+z^(2r), Psi=x^2/2+mu*z^(2q)/(2q*(2q-1)).

    Each tuple represents rational coefficient * B(beta_args) * h^power.
    """
    if not isinstance(q,int) or q<2:
        raise ValueError("the auxiliary Hessian must start on the x axis")
    weighted_regime(r)
    Cs,Ca,m=map(Q,(C_shell,C_aux,mu))
    if min(Cs,Ca,m)<0:
        raise ValueError("nonnegative model inputs required")
    f=Q(3*r-1,2*r)
    return {"pure":(f,16*Cs*(2*r-1),(1-Q(1,2*r),Q(3,2))),
            "baseline":(f,4*Ca*(2*r-1),(1-Q(1,2*r),Q(3,2))),
            "growth":(Q(r+2*q-1,2*r),4*Ca*m/r,(Q(2*q-1,2*r),Q(3,2)))}

def perspective_hessian(x,z):
    """Exact rank-one Hessian triple (xx,xz,zz) of x^2/(2*(1-z))."""
    x,z=map(Q,(x,z))
    if z>=1:
        raise ValueError("perspective requires z < 1")
    d=1-z
    return 1/d,x/d**2,x*x/d**3

def perspective_true_kernels(r,q,mu,x,z):
    """Pure det Hessian and mixed cofactor kernel on the actual perspective model."""
    if not isinstance(r,int) or r<2 or not isinstance(q,int) or q<2:
        raise ValueError("r,q >=2")
    z,mu=map(Q,(z,mu))
    if mu<0:
        raise ValueError("nonnegative auxiliary growth required")
    H=perspective_hessian(x,z)
    L=2*r*(2*r-1)*z**(2*r-2)
    return 2*L*H[0],(L+2*mu*z**(2*q-2))*H[0]

if __name__=="__main__":
    assert [weighted_regime(3,j)["auxiliary"] for j in (2,4,6,None)]==[1,Q(4,3),Q(4,3),Q(4,3)]
    a=perspective_hessian(Q(1,3),Q(1,5))
    assert a[0]*a[2]-a[1]**2==0
    print("A195 actual axis-growth threshold controls: OK")

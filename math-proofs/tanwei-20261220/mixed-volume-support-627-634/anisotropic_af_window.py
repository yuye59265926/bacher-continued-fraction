"""Exact near-Haar sector constants for projective mixed AF.
Standard library. Endpoints refer to bounds on the JOINT filler density.
The input energy and pair volumes must be normalized by the Haar context C.
"""
from fractions import Fraction as F
from math import factorial

def product_window(windows):
    """Compose independent filler density bands l_i <= f_i <= u_i."""
    lo=hi=F(1)
    for a,b in windows:
        a,b=F(a),F(b)
        if not 0<=a<=1<=b:raise ValueError("individual probability density bands must meet 1")
        lo*=a;hi*=b
    return lo,hi

def plane_normal_multipliers(D,r,field,n):
    """Degree 0..n multipliers of normalized projective r-plane averaging, adjoint times itself."""
    if not isinstance(D,int) or not isinstance(r,int) or not isinstance(n,int) or not 2<=r<=D or n<0 or field not in ("R","C"):
        raise ValueError("invalid projective or plane dimensions")
    b=F(1,2) if field=="R" else F(1)
    a=b*(D-1); ar=b*(r-1); out=[F(1)]
    for j in range(n):out.append(out[-1]*(a-ar+j)*(b+j)/((a+j)*(ar+b+j)))
    return tuple(out)

def signed_sector(D,k,field,alpha,lo,hi):
    """Return exact R, lower/upper coercivity, cross prefactor (excluding sqrt R)."""
    q=F(alpha)/2;l,u=F(lo),F(hi)
    if not isinstance(D,int) or not isinstance(k,int) or not 2<=k<=D or field not in ("R","C") or not 0<q<1 or not 0<=l<=1<=u:
        raise ValueError("invalid space, alpha, or density interval")
    b=F(1,2) if field=="R" else F(1)
    a=(D-1)*b
    R=q*a/(b*(a+b+q))*plane_normal_multipliers(D,D-k+2,field,1)[1]
    w=u-l
    return dict(R=R,lower=l-w*R,upper=u+w*R,cross_width=w/2,lo=l,hi=u)

def normalized_af_budget(D,k,field,alpha,lo,hi,energy,pmax,kappa):
    """Inequality bounds for AF gap divided by C*^2.
    pmax = max of normalized self-volumes B(mu,mu)/C*, B(nu,nu)/C*.
    The upper uses sqrt(R) <= (1+R)/2 for rationality.
    """
    b=signed_sector(D,k,field,alpha,lo,hi)
    if b["lower"]<=0:raise ValueError("coercivity window not certified")
    E,p,k=map(F,(energy,pmax,kappa))
    if min(E,p,k)<0:raise ValueError("negative normalized data")
    R,L,U,z=b["R"],b["lower"],b["upper"],b["cross_width"]
    return L*max(p*E,b["lo"]*E*E/4),k*E*((U+z*(1+R)/2)**2+b["hi"]*U)

def cp2_tilted_countercontrol(L=16,uniform_mass=F(1,100)):
    """Exact signed quadratic for alpha=1 and tau=(delta_e1+delta_e2)/2-delta_e3.
    Filler on CP^2 has angular density a mixture of Haar and normalized |y3|^(2L).
    Returned quadratic is not an AF-deficit counterexample.
    """
    if not isinstance(L,int) or L<0:raise ValueError("need integer L>=0")
    u=F(uniform_mass)
    if not 0<=u<=1:raise ValueError("uniform mass outside [0,1]")
    b=F(8,15) # Haar E |y1|; both Beta factors given in proof.
    r=F(1)
    z=b
    for j in range(L):
        r*=F(2*j+3,2*j+2) # (3/2)_L / L!
        z*=F(2*j+6,2*j+7) # Gamma(3+L)/Gamma(7/2+L) relative to Haar
    y1=(1-u)*z+u*b
    y3=(1-u)*z*r+u*b
    Z=F(2,(L+1)*(L+2))
    return dict(lo=u,hi=u+(1-u)/Z,y1=y1,y3=y3,quadratic=y3/2-2*y1)

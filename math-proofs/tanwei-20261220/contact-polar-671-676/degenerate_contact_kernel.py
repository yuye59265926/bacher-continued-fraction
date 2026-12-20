"""A194 exact degenerate isolated contact kernels (#671)."""
from fractions import Fraction as Q

def true_level_coefficients(jump,upper,kappa):
    """The exact coefficients for the true shell and auxiliary fluxes."""
    b,s,k=map(Q,(jump,upper,kappa))
    if not (0<b<=1 and 0<s<=1 and 0<=k<=1):
        raise ValueError("invalid unit-bounded jump data")
    return b*s*s/20,b*(s-k*k*s**3/3)/20

def _matrix(H):
    a,b,c=map(Q,H)
    if min(a,c)<0 or a*c<b*b:
        raise ValueError("matrix not PSD")
    return a,b,c

def anisotropic_kernel_terms(order,H,jump=1,upper=Q(1,2),kappa=1):
    """Exact terms (power, rational coefficient, beta arguments) for #671.

    Coefficients multiply h**power * beta(arg0,arg1). All coordinates are
    physical coordinate choices of F=x^2+z**(2*order), not arbitrary axes.
    """
    r=order
    if not isinstance(r,int) or r<2:
        raise ValueError("an isolated degenerate even contact power is required")
    xx,xz,zz=_matrix(H)
    s,a=true_level_coefficients(jump,upper,kappa)
    slow,fast=Q(r+1,2*r),Q(3*r-1,2*r)
    beta_slow=(Q(1,2*r),Q(3,2))
    beta_fast=(1-Q(1,2*r),Q(3,2))
    return {"shell":(fast,16*s*(2*r-1),beta_fast),
            "aux_x":(fast,4*a*(2*r-1)*xx,beta_fast),
            "aux_z":(slow,4*a*zz/r,beta_slow)}

def tangent_ribbon_local(gradient,hess_F,hess_aux,jump=1,upper=Q(1,2),kappa=1):
    """Local true density per parameter whose plane velocity is J grad F.

    With that unnormalized velocity, no Euclidean arc normalization is
    needed: the two determinants reduce to v^T H v. This routine needs
    the supplied actual gradient and both actual Hessians.
    """
    x,z=map(Q,gradient)
    v=(-z,x)
    if v==(0,0):
        raise ValueError("not a regular positive level")
    def quadratic(H):
        a,b,c=_matrix(H)
        return a*v[0]**2+2*b*v[0]*v[1]+c*v[1]**2
    C_s,C_a=true_level_coefficients(jump,upper,kappa)
    return C_s*quadratic(hess_F),C_a*quadratic(hess_aux)

if __name__=="__main__":
    t=anisotropic_kernel_terms(2,(0,0,1))
    assert (t["shell"][0],t["aux_z"][0])==(Q(5,4),Q(3,4))
    assert tangent_ribbon_local((2,0),(2,0,0),(0,0,1))==(0,Q(11,120))
    print("A194 actual degenerate kernel direction control: OK")

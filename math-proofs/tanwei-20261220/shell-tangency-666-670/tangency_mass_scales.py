"""A193 exact transverse-layer totals near tangency (#670)."""
from fractions import Fraction as Q

def _args(R,c,b,s,eta,k):
    R,c,b,s,eta,k=map(Q,(R,c,b,s,eta,k))
    if not (R>0 and 0<=c<=R and 0<b<=1 and 0<s<=1 and eta>=0 and 0<=k<=1):
        raise ValueError("outside the specified shell/hinge model")
    return R,c,b,s,eta,k

def sphere_pi_mass(R,c,b,s,eta,kappa):
    """Complete spherical intersection mass per dy, as coefficient of pi."""
    R,c,b,s,eta,k=_args(R,c,b,s,eta,kappa)
    cross=s-k*k*(c/R)**2*s**3/3
    return 2*b*(R*R-c*c)/R*(s*s/(20*R)+eta*cross/20)

def cylinder_mass(R,c,b,s,eta,kappa,half_window):
    """Per dy, (coefficient,radicand) means coefficient*sqrt(radicand)."""
    R,c,b,s,eta,k=_args(R,c,b,s,eta,kappa)
    ell=Q(half_window)
    if ell<=0:
        raise ValueError("the axial observation window must have positive length")
    cross=s-k*k*(c/R)**2*s**3/3
    return 4*ell*b*eta*cross/(20*R),R*R-c*c

def asymptotic_coefficients(R,b,s,eta,kappa,half_window):
    """Sphere limit /h in units of pi; cylinder limit /sqrt(h) as a surd."""
    R,c,b,s,eta,k=_args(R,R,b,s,eta,kappa)
    ell=Q(half_window)
    if ell<=0:
        raise ValueError("bad observation window")
    cross=s-k*k*s**3/3
    sphere=4*b*(s*s/(20*R)+eta*cross/20)
    cyl=4*ell*b*eta*cross/(20*R)
    return sphere,(cyl,2*R)

def higher_order_mass(order,half_window,radial_jump,hinge_jump,aux_curvature):
    """(factor, exponent) for factor*h**exponent in the explicit high-order model."""
    ell,a,b,eta=map(Q,(half_window,radial_jump,hinge_jump,aux_curvature))
    if not isinstance(order,int) or order<1 or min(ell,a,b)<=0 or eta<0:
        raise ValueError("invalid order, widths or observation window")
    return 2*ell*order*a*b*eta/5,Q(2*order-1,2*order)

def nondegenerate_tangency_pi(A,H,shell_weight,aux_weight,jump):
    """Linear coefficient /pi, as (rational multiplier, determinant radicand).

    A,H are symmetric triples (00,01,11) on the actual tangent plane.
    Inputs shell_weight,aux_weight are the trace-integral weights C_s,C_a.
    """
    a,b,c=map(Q,A)
    d,e,f=map(Q,H)
    ks,ka,B=map(Q,(shell_weight,aux_weight,jump))
    det=a*c-b*b
    if a<=0 or det<=0 or min(d,f,ks,ka)<0 or d*f<e*e or B<=0:
        raise ValueError("requires positive definite contact and PSD auxiliary")
    tr=(c*d+a*f-2*b*e)/det
    return 2*B*(2*ks+ka*tr),det

if __name__=="__main__":
    assert asymptotic_coefficients(1,1,Q(1,2),Q(1,2),1,1)==(Q(23,240),(Q(11,240),2))
    assert higher_order_mass(2,1,1,1,1)==(Q(4,5),Q(3,4))
    assert cylinder_mass(1,Q(1,2),1,Q(1,2),0,1,1)[0]==0
    print("A193 tangency mass minimal controls: OK")

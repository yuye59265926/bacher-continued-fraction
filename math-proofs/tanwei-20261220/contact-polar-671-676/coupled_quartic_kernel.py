"""A196: exact geometry inputs for the coupled quartic kernels in #673."""
from fractions import Fraction as Q

def quartic_hessian(a,z1,z2):
    a,x,y=map(Q,(a,z1,z2))
    return (12*x*x+2*a*y*y,4*a*x*y,12*y*y+2*a*x*x)

def convexity_certificate(a):
    """Sharp global convex range with an exact failing point if outside."""
    a=Q(a)
    if a<0:
        return {"convex":False,"witness":(1,0),"H":quartic_hessian(a,1,0)}
    if a>6:
        return {"convex":False,"witness":(1,1),"H":quartic_hessian(a,1,1)}
    return {"convex":True,"det_lower_multiplier":12*(6-a)*(a+2)}

def quartic_mass_weights(jump,upper,kappa):
    """Multipliers of actual 3D determinant and cofactor sublevel integrals."""
    b,s,k=map(Q,(jump,upper,kappa))
    if not (0<b<=1 and 0<s<=1 and 0<=k<=1):
        raise ValueError("bad true jumps or matrix scale")
    return b*s**3/15,b*(s*s/2-k*k*s**4/4)/15

def radial_true_integrals(aux_axial=0,aux_null_trace=0,growing_null=0):
    """P_2 exact masses as (rational, pi power, h power) terms.

    Auxiliary includes constant xx coefficient, constant H_null trace,
    and growing_null times z_1^2 e_z1 e_z1 along the real null plane.
    """
    x,t,g=map(Q,(aux_axial,aux_null_trace,growing_null))
    if min(x,t,g)<0:
        raise ValueError("require nonnegative auxiliary coefficients")
    return {"pure":(Q(12),2,Q(2)),
            "axial":(6*x,2,Q(2)),
            "null":(Q(32,3)*t,1,Q(3,2)),
            "growing":(Q(3,4)*g,2,Q(2))}

if __name__=="__main__":
    assert convexity_certificate(2)["convex"] and not convexity_certificate(7)["convex"]
    assert quartic_mass_weights(1,Q(1,2),1)==(Q(1,120),Q(7,960))
    assert radial_true_integrals(1,1,1)["null"]==(Q(32,3),1,Q(3,2))
    print("A196 convex coupled quartic kernel controls: OK")

"""Rational anchor and equality-propagation budgets for independent mixed AF.
Uses conservative constants from #630, not optimal estimates.
Python standard library only.
"""
from fractions import Fraction as F

def anchored_quadratic(q,c,a):
    """B(t,s)^2/B(s,s)-B(t,t), given q=B(t,t), c=B(t,s), a=B(s,s)>0."""
    q,c,a=map(F,(q,c,a))
    if a<=0:raise ValueError("anchor must have positive self value")
    return c*c/a-q

def replacement_budget(k,floor,A0):
    """One uniform-filler replacement constant and its product for k-2 replacements."""
    l,A=F(floor),F(A0)
    if not isinstance(k,int) or k<2 or not (0<l<=1 and 0<A<=1):
        raise ValueError("invalid slot count, floor, or uniform full volume")
    a=l**(k-1)*A
    d=(1+a**(-2))/l
    C=d+2*d/a**2+2/a**4
    return dict(anchor_floor=a,integrated_local_budget=d,step=C,all_steps=C**(k-2))

def energy_gap_constants(D,k,field,alpha,floor,ceiling,A0,Cstar,kappa,eta):
    """Constants c,C with c*E <= AF gap <= C*E under the paper's assumptions.
    At least one self value is >= eta. L-infinity bounds are per filler;
    all three moment constants refer to normalized angular probability vectors.
    """
    l,u,q,A,c0,k0,e=map(F,(floor,ceiling,alpha,A0,Cstar,kappa,eta))
    if (not isinstance(D,int) or not isinstance(k,int) or not 2<=k<=D or field not in ("R","C")
        or not 0<q<2 or not 0<l<=1<=u or not 0<c0<=1 or not 0<k0<=1
        or A!=c0*k0 or not 0<e<=1):
        raise ValueError("inconsistent geometric budget")
    d=replacement_budget(k,l,A)
    a=d["anchor_floor"]
    low,high=l**(k-2),u**(k-2)
    r=D-k+2;b=F(1,2) if field=="R" else F(1);beta=q/2
    R=beta*(D-r)/(r*(b*D+beta))
    U=high+(high-low)*R
    q0=F(0) if R==0 else (1+R)/2 # rational upper bound for sqrt(R)
    x=U+(high-low)*q0/2
    loss=(1+A*x/a)**2
    return dict(lower=e**2*a*c0/(d["all_steps"]*loss),
                upper=c0*c0*k0*x*x+c0*U,coefficient_norm_upper=x,
                **d)

"""Exact normalized projective Jacobi multipliers and mixed AF deficit checks.
Python standard library. alpha in (0,2) as a rational; projective spaces over
R or C. Outputs normalized by each kernel's degree-zero integral.
"""
from fractions import Fraction as F

def parameters(D,field):
    if not isinstance(D,int) or D<2 or field not in ("R","C"):
        raise ValueError("need ambient dimension >=2 and field R or C")
    b=F(1,2) if field=="R" else F(1)
    return (D-1)*b,b

def normalized_multipliers(D,field,alpha,n):
    """Pairs for (1-t)^(alpha/2) and t^(alpha/2), degrees 0 through n."""
    a,b=parameters(D,field);q=F(alpha)/2
    if not 0<q<1 or not isinstance(n,int) or n<0:
        raise ValueError("alpha must be in (0,2), n a nonnegative integer")
    c=d=F(1);rows=[(c,d)]
    for j in range(n):
        c *= (j-q)*(b+j)/((a+j)*(a+b+q+j))
        d *= -(j-q)/(a+b+q+j)
        rows.append((c,d))
    return tuple(rows)

def transfer_peak_normalized(D,field,alpha):
    """Sharp max over j>=1 of cosine_j^2 / (-chord_j), normalized constants."""
    a,b=parameters(D,field);q=F(alpha)/2
    if not 0<q<1:raise ValueError("alpha must be in (0,2)")
    return q*a/(b*(a+b+q))

def mixed_af_budget(kappa,pp,pq,qq):
    """Exact gap, antipodal energy, and comparison bounds for valid angular data.
    pp,pq,qq are the three pair integrals for the chordal kernel, not volumes
    already scaled by a context constant. kappa is the uniform potential.
    """
    k,p,r,q=map(F,(kappa,pp,pq,qq))
    if not (0<=p<=k and 0<=q<=k and r>=0):
        raise ValueError("invalid pair integrals")
    a,b,c=k-p,k-q,k-r
    if a*b<c*c:raise ValueError("centered Gram matrix must be PSD")
    E=2*r-p-q;gap=r*r-p*q
    return dict(energy=E,deficit=gap,lower=max(max(p,q)*E,E*E/4),upper=k*E)

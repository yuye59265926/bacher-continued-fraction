"""A210: exact A_xz curved-arc roof and two-level/gauge controls.

Physical arc A_xz uses (w, 1/4+sqrt(w)), 0<=w<=1/16, plus 0 and e_x.
The fixed-box formula is per unit third-slot curvature; measured physical
box is (x0,u] x [0,u] at z=r. N arguments are true right CDF values.
"""
from fractions import Fraction as F


def curved_roof(x,r):
    """Return (H_r(x), H'_r(x+)), for r>0."""
    x,r=F(x),F(r)
    if r<=0:
        raise ValueError("r must be positive")
    if x<=-2*r:
        return r/4-r*r/(4*x),r*r/(4*x*x)
    e=x/16+r/2
    return (x,F(1)) if x>=e else (e,F(1,16))


def tail_inverse(q,r):
    q,r=F(q),F(r)
    if not 0<r or not r/4<q<=3*r/8:
        raise ValueError("q must lie on the true curved tail")
    return -r*r/(4*(q-r/4)),4*(q-r/4)**2/(r*r)


def two_level_kernel(x1,x2,r,N):
    """H3 per unit of t,r curvature, where t<min two actual levels."""
    if not x1<x2:
        raise ValueError("two ordered physical cutoffs required")
    q1,b1=curved_roof(x1,r)
    q2,b2=curved_roof(x2,r)
    return (b2*F(N(q2))-b1*F(N(q1)))/6


def box_kernel(x0,u,r,N1,N2):
    """Exact H3 box (x0,u]×[0,u], including the actual finite cut tail."""
    x0,u,r=F(x0),F(u),F(r)
    if not x0<0<r<=u:
        raise ValueError("require x0<0<r<=u")
    q,b=curved_roof(x0,r)
    return (F(N1(u))*F(N2(u))-b*F(N1(q))*F(N2(q)))/6


def gauge_models(q,r1=1,r2=F(6,5)):
    """Nonproportional true cumulative values on the certified example I."""
    q,r1,r2=F(q),F(r1),F(r2)
    if not F(349,1000)<=q<=F(351,1000) or (r1,r2)!=(1,F(6,5)):
        raise ValueError("use the explicit two-fibre counterexample window")
    a,b=(q-r1/4)**-2,(q-r2/4)**-2
    return 5*a-b,6*a-b


if __name__=="__main__":
    assert curved_roof(-4,1)==(F(5,16),F(1,64))
    assert tail_inverse(F(5,16),1)==(-4,F(1,64))
    p,q=F(349,1000),F(351,1000)
    N=lambda s:gauge_models(s)[0]
    M=lambda s:gauge_models(s)[1]
    for r,c in ((1,F(1)),(F(6,5),F(5,6))):
        x,y=tail_inverse(p,r)[0],tail_inverse(q,r)[0]
        assert two_level_kernel(x,y,r,N)==c*two_level_kernel(x,y,r,M)
    print("A210: exact arc, curved inverse and two-fibre gauge controls pass")

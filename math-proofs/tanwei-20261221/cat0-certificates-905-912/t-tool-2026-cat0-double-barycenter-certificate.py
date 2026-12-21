"""A429. Exact rational CAT(0) diameter-two squared-distance diagnostics.

Inputs are squared distances and positive rational population weights.
A variance check audits a supplied pair of barycentric distance profiles
against the finite inequalities used here; it is NOT a CAT(0) recognition
test and does not assert that abstract profiles have a geometric realization.
"""
from fractions import Fraction as F
from itertools import combinations, product


def directional_bound(p,q):
    """Sharp bound for Q2/norm2 with this number of positive/negative labels."""
    if min(p,q)<1:
        raise ValueError("both sign supports must be nonempty")
    if min(p,q)==1:
        return max(F(0),F(2*(max(p,q)-2),p+q))
    return F(4*p*q,p+q)-4


def lingoes(m,diameter=2):
    """Sharp worst off-diagonal squared pad over CAT(0) m-point metrics."""
    d=F(diameter)
    if m<2 or d<=0:
        raise ValueError("m>=2 and diameter>0")
    return F(d*d,4)*max(directional_bound(1,m-1),
                        directional_bound(m//2,m-m//2))


def slope_qsqrt2(m):
    """Right slope B'_m(0+) as rational x + rational y * sqrt(2); diameter 2."""
    if m<4:
        raise ValueError("slope formula provided for m>=4")
    if m in (4,5):
        return (-F(4,m),F(0))
    h=F(m,(m*m)//4)
    return 8/h-4,-4/h


def qs_sign(x,y):
    """Exact sign of x+y*sqrt(2)."""
    x,y=F(x),F(y)
    if x==0:
        return (y>0)-(y<0)
    if y==0 or ((x>0)==(y>0)):
        return (x>0)-(x<0)
    h=x*x-2*y*y
    return ((h>0)-(h<0))*((x>0)-(x<0))


def product_stars(p,q,u=1,v=1):
    """Squared table, normalized witness and common-center squared profiles.

    True CAT(0) product realized by leaf points on each factor's axes.
    If one group size is one, its point's actual barycenter is itself,
    NOT the common product center; use star_anchor for a single anchor.
    """
    u,v=F(u),F(v)
    if min(p,q)<2 or min(u,v)<=0:
        raise ValueError("two genuine positive-radius star factors required")
    T=list(range(p+q))
    side=[0]*p+[1]*q
    radii=[u*u]*p+[v*v]*q
    D=[[F(0) if i==j else 4*radii[i] if side[i]==side[j]
        else radii[i]+radii[j] for j in T] for i in T]
    z=[F(1,p)]*p+[F(-1,q)]*q
    return D,z,radii,radii[:]


def star_anchor(p,u=1):
    """Squared table of p>0 equal arms and a labeled center, with witness."""
    u=F(u)
    if p<1 or u<=0:
        raise ValueError("positive radius and at least one arm")
    a=u*u
    D=[[F(0) if i==j else a if min(i,j)==0 else 4*a
        for j in range(p+1)] for i in range(p+1)]
    return D,[-F(1)]+[F(1,p)]*p


def quadratic(D,z):
    return sum(F(z[i])*F(z[j])*F(D[i][j])
               for i,j in product(range(len(z)),repeat=2))


def _triangle_upper(square,a,b):
    # Checks only d_ij <= distance to the proposed anchor via two sides.
    h=square-a-b
    return h<=0 or h*h<=4*a*b


def audit(D,z,mu_radii2,nu_radii2,barycenters_d2=0):
    """Audit split of M*N-Q2 into nonnegative terms in diameter-two units.

    Give z with every entry nonzero and sum zero; both sign sizes >=2.
    The two radii arrays and barycenter separation are squared. Checks the
    anchor triangles actually used, symmetry, and both directional sets of
    finite variance comparisons; no embedding or all-metric validation.
    Returns exact directional Q2, squared norm, cap, and gap components.
    """
    n=len(z)
    if len(D)!=n or any(len(row)!=n for row in D) or len(mu_radii2)!=n or len(nu_radii2)!=n:
        raise ValueError("dimension mismatch")
    D=[list(map(F,row)) for row in D]
    z=list(map(F,z))
    x,y=list(map(F,mu_radii2)),list(map(F,nu_radii2))
    b=F(barycenters_d2)
    if any(a==0 for a in z) or sum(z)!=0:
        raise ValueError("expect a nonzero zero-sum signed weight on each label")
    if b<0 or min(x+y)<0 or any(D[i][i] for i in range(n)):
        raise ValueError("negative radial profile or nonzero diagonal")
    for i,j in combinations(range(n),2):
        if D[i][j]!=D[j][i] or not 0<D[i][j]<=4:
            raise ValueError("distinct labels with squared distances in (0,4]")
    P=[i for i,a in enumerate(z) if a>0]
    Q=[i for i,a in enumerate(z) if a<0]
    p,q=len(P),len(Q)
    if min(p,q)<2:
        raise ValueError("two nonsingleton populations needed")
    mass=sum(z[i] for i in P)
    z=[a/mass for a in z]
    for S,a in ((P,x),(Q,y)):
        if any(not _triangle_upper(D[i][j],a[i],a[j])
               for i,j in combinations(S,2)):
            raise ValueError("anchored triangle upper check failed")
    vp=sum(z[i]*x[i] for i in P)
    vq=-sum(z[j]*y[j] for j in Q)
    gp={j:sum(z[i]*D[i][j] for i in P)-vp-x[j] for j in Q}
    gq={i:-sum(z[j]*D[i][j] for j in Q)-vq-y[i] for i in P}
    g_p_at_q=sum(z[i]*y[i] for i in P)-vp-b
    g_q_at_p=-sum(z[j]*x[j] for j in Q)-vq-b
    if min(list(gp.values())+list(gq.values())+[g_p_at_q,g_q_at_p])<0:
        raise ValueError("negative finite variance slack; check profiles")
    cross=-sum(z[i]*z[j]*D[i][j] for i,j in product(P,Q))
    G=cross-vp-vq-b
    assert G==-sum(z[j]*gp[j] for j in Q)+g_q_at_p
    assert G==sum(z[i]*gq[i] for i in P)+g_p_at_q
    within=lambda S:sum(z[i]*z[j]*D[i][j] for i,j in product(S,repeat=2))
    sp=2-F(4,p)-within(P)+2*vp
    sq=2-F(4,q)-within(Q)+2*vq
    h=F(1,p)+F(1,q)
    M=directional_bound(p,q)
    N=sum(a*a for a in z)
    terms=(M*(N-h),sp,sq,2*G,2*b)
    val=quadratic(D,z)
    if min(terms)<0 or sum(terms)!=M*N-val:
        raise ArithmeticError("nonnegative-gap identity failed")
    return {"bound":M,"Q2":val,"norm2":N,"terms":terms,
            "variance_slack":(gp,gq,g_p_at_q,g_q_at_p)}

"""A315: optimal two-row stencil after subtracting known pure-mask volume.

Target is coeff[t^(D-1)*lambda] for total-degree <=D, D=d-1. All
rational plans/witnesses use Fractions. The Chebyshev angles below are
floating representations of algebraic nodes, with exact theoretical
quadrature weights. Do not treat rounded ideal nodes as exact.
"""
from fractions import Fraction as F
from math import cos, pi, prod, factorial


def check_D(D):
    if type(D) is not int or D<1:
        raise ValueError("residual total degree D must be a positive integer")


def rational_plan(D,nodes=None):
    """Minimum-sized exact stencil at D distinct rational offsets."""
    check_D(D)
    if nodes is None:
        t=(F(3,2),) if D==1 else tuple(1+F(j,D-1) for j in range(D))
    else:
        t=tuple(map(F,nodes))
    if len(set(t))!=D or len(t)!=D or any(not 1<=v<=2 for v in t):
        raise ValueError("need D distinct exact offsets in [1,2]")
    g=tuple(1/prod((v-u for u in t if u!=v),start=F(1)) for v in t)
    rows=tuple((v,s,s*w/2) for v,w in zip(t,g) for s in (1,-1))
    return {"nodes_weights":rows,"amplification":sum(abs(a) for _,_,a in rows)}


def theoretical_gain(D):
    check_D(D)
    return 1 if D==1 else 2**(2*D-3)


def ideal_plan(D):
    """Ideal Chebyshev stencil (nodes printed approximately, weights exact)."""
    check_D(D)
    if D==1:
        return rational_plan(D)
    k=D-1
    A=theoretical_gain(D)
    rows=[]
    for j in range(k+1):
        t=(3+cos(j*pi/k))/2
        a=F((-1)**j*A,k)*F(1,2 if j in (0,k) else 1)
        for s in (1,-1):
            rows.append((t,s,s*a/2))
    return {"nodes_weights":tuple(rows),"amplification":A}


def extract_exact(D,volume,mask_volume,nodes=None):
    """Apply exact rational plan to V/vol(B) minus known mask-only volumes.

    Both inputs are sequences following rational_plan()["nodes_weights"].
    Convert nonnegative squared intensities to volumes BEFORE subtraction.
    """
    W=rational_plan(D,nodes)["nodes_weights"]
    if len(volume)!=len(W) or len(mask_volume)!=len(W):
        raise ValueError("wrong number of physical observations")
    return sum((w*(F(a)-F(b)) for (_,_,w),a,b in zip(W,volume,mask_volume)),F(0))


def witness_lines(D,points):
    """D affine factors of a polynomial vanishing at <=2D-1 sample points.

    The polynomial has both coeff[t^D]=0 and coeff[t^(D-1)*lambda]=1.
    Each factor is a*t+b*lambda+c. This diagnoses adaptive exact traces
    after their points have been observed; it does not build physical bodies.
    """
    check_D(D)
    P=sorted(set((F(t),F(s)) for t,s in points),key=lambda p:(p[1],p[0]))
    M=len(P)
    if M>2*D-1:
        raise ValueError("constructive witness only for <=2D-1 distinct nodes")
    if M==0:
        return ((F(0),F(1),F(0)),)+((F(1),F(0),F(0)),)*(D-1)
    rows={}
    for t,s in P:
        rows.setdefault(s,[]).append(t)
    horizontal=max(rows,key=lambda s:len(rows[s]))
    if len(rows[horizontal])>=M-D+1:
        L=[(F(0),F(1),-horizontal)]
        L.extend((F(1),F(0),-t) for t,s in P if s!=horizontal)
        L.extend([(F(1),F(0),F(0))]*(D-len(L)))
        return tuple(L)
    p=M-D
    offset=(M+1)//2
    out=[]
    paired=set()
    for j in range(p):
        a,b=P[j];c,e=P[j+offset]
        assert b!=e
        slope=(c-a)/(b-e)
        out.append((F(1),slope,-a-slope*b))
        paired.update((j,j+offset))
    remaining=[P[i] for i in range(M) if i not in paired]
    t,s=remaining.pop(0)
    out.append((F(0),F(1),-s))
    out.extend((F(1),F(0),-v) for v,_ in remaining)
    assert len(out)==D
    return tuple(out)


def eval_witness(lines,t,s):
    t,s=F(t),F(s)
    return prod((a*t+b*s+c for a,b,c in lines),start=F(1))


def cheb_shifted(k):
    """Exact ordinary coefficients of T_k(2t-3), ascending in t."""
    if k<0:
        raise ValueError("nonnegative degree")
    p=(1,)
    if k==0:
        return p
    q=(-3,2)
    for m in range(1,k):
        n=[0]*(len(q)+1)
        for j,v in enumerate(q):
            n[j]-=6*v
            n[j+1]+=4*v
        for j,v in enumerate(p):
            n[j]-=v
        p,q=q,tuple(n)
    return q


def zonal_rank_leads(d,epsilon=F(1,10**6),mu=F(1,10**6)):
    """Leading-degree certificate for physical local coefficient surjectivity.

    At h0=1+epsilon*(z^2-1/d), g=mu*z^(2d), z=last sphere coordinate.
    Return each derivative polynomial's (degree, leading radial coeff,
    leading Minkowski coeff), ignoring known mean coefficient (D,0).
    Take epsilon,mu smaller if needed to fit any given positive C^2 or H^s
    window; all nonzero leading coefficients then still certify full rank.
    """
    if type(d) is not int or d<2 or not epsilon or not mu:
        raise ValueError("need d>=2 and nonzero leading amplitudes")
    e,h=F(epsilon),F(mu)
    D=d-1
    u,v=2,2*d
    out={}
    for i in range(D+1):
        for j in range(D+1-i):
            a=D-i-j
            if not a and not j:
                continue
            c=F(d*factorial(D),factorial(a)*factorial(i)*factorial(j))
            lead_r=c*e**a*h**j
            lead_m=c*((1-u)*e)**a*((1-v)*h)**j*F(a*(u+1)+j*(v+1)+i,D)
            out[i,j]=(u*a+v*j,lead_r,lead_m)
    return out


if __name__=="__main__":
    for d in (2,3,4,8,10):
        D=d-1
        print(d,"queries",2*D,"rational gain",rational_plan(D)["amplification"],
              "ideal gain",theoretical_gain(D))

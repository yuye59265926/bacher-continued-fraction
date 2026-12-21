"""A312: exact radial and Minkowski area masks for near-circular convex bodies.

A mode table is {n:(cosine coefficient, sine coefficient)}. Body and mask
profiles are added radially BEFORE measuring. The tool reasons about exact
normalized area Y=A/(2*pi) and normalized origin intensity I=Y^2.
Standard-library Fractions throughout. It is not passive Fourier imaging.
"""
from fractions import Fraction as F
from math import isqrt


def profile(table):
    out={}
    for n,(a,b) in table.items():
        if type(n) is not int or n<0 or (n==0 and b):
            raise ValueError("nonnegative modes; sine at 0 must vanish")
        a,b=F(a),F(b)
        if a or b:
            out[n]=a,b
    return out


def derivative_bounds(table):
    """Simple exact sufficient L-infty bounds at derivative orders 0,1,2."""
    p=profile(table)
    return tuple(sum((n**j*(abs(a)+abs(b)) for n,(a,b) in p.items()),F(0))
                 for j in (0,1,2))


def combine(f,g):
    f,g=profile(f),profile(g)
    out={}
    for n in set(f)|set(g):
        a,b=f.get(n,(0,0));c,d=g.get(n,(0,0))
        out[n]=a+c,b+d
    return profile(out)


def negate(f):
    return {n:(-a,-b) for n,(a,b) in profile(f).items()}


def inner(f,g):
    f,g=profile(f),profile(g)
    z=f.get(0,(0,0))[0]*g.get(0,(0,0))[0]
    return z+sum((F(a*c+b*d,2) for n,(a,b) in f.items()
                  if n and n in g for c,d in [g[n]]),F(0))


def normalized_area(body,mask=None,*,require_convex=True):
    """Y=(1/2) mean (1+f+g)^2, the true normalized area.
    
    The sufficient curvature check is conservative for mode-table input;
    pass require_convex=False only for algebra, not a physical certificate.
    """
    h=combine(body,mask or {})
    A,B,C=derivative_bounds(h)
    if require_convex and not (A<1 and C<1-A):
        raise ValueError("unable to certify convexity by sufficient coefficient bound")
    return F(1,2)+h.get(0,(0,0))[0]+inner(h,h)/2


def origin_intensity(body,mask=None):
    return normalized_area(body,mask)**2


def cosine_or_sine_mask(n,eta=F(1,32),sine=False):
    eta=F(eta)
    if type(n) is not int or n<0 or (n==0 and sine) or not 0<eta<=F(1,16):
        raise ValueError("valid mode and positive curvature allowance eta<=1/16")
    q=eta/max(1,n*n)
    return {n:(F(0),q) if sine else (q,F(0))}


def area_to_coefficient(Y0,Yg,n,eta=F(1,32),sine=False):
    """Recover one exact Fourier coordinate using normalized area readings."""
    g=cosine_or_sine_mask(n,eta,sine)
    q=max(g[n])
    Q=F(Yg)-F(Y0)-inner(g,g)/2-g.get(0,(0,0))[0]
    return Q/q if n==0 else 2*Q/q


def solve_area_profile(raw_base,masked_area):
    """raw_base is Y_0; masked_area is [(mode,sine,eta,Y_g),...].
    
    For noisy intensities I first clip to the guaranteed positive physical
    interval and take square roots; this helper accepts Y, not I.
    """
    d={}
    for n,sine,eta,Y in masked_area:
        A,B=d.get(n,(F(0),F(0)))
        c=area_to_coefficient(raw_base,Y,n,eta,sine)
        d[n]=(A,c) if sine else (c,B)
    return profile(d)


def _ceil_sqrt(n):
    k=isqrt(n)
    return k if k*k==n else k+1


def localized_witness(N,twice_s=5,kappa=F(1,6**5*32),eta=F(1,32)):
    """Return +/-f blind pair for ALL C^2 masks, and exact certificates.
    
    twice_s is an integer >=5. f = scale * d^2(F_N(2theta) cos(4Ntheta)).
    Each mask must obey |g|,|g'|,|g''|<=eta. The data bound covers I, not
    only normalized area. Small kappa by default guarantees curvature;
    larger kappa is accepted if the returned profile really passes checks.
    """
    kappa,eta=F(kappa),F(eta)
    if type(N) is not int or N<2 or type(twice_s) is not int or twice_s<5:
        raise ValueError("N>=2 and twice_s>=5 must be integers")
    if kappa<=0 or not 0<eta<=F(1,16):
        raise ValueError("positive witness scale and eta<=1/16")
    power=twice_s+5
    den=N**(power//2)*(_ceil_sqrt(N) if power%2 else 1)
    scale=kappa/den
    psi={4*N:(F(1),F(0))}
    for k in range(1,N):
        a=1-F(k,N)
        psi[4*N-2*k]=(a,F(0))
        psi[4*N+2*k]=(a,F(0))
    f={n:(-scale*n*n*a,F(0)) for n,(a,b) in psi.items()}
    bounds=derivative_bounds(f)
    if max(bounds)>F(1,16):
        raise ValueError("kappa too large for certified physical near-disk pair")
    at0=sum(a for a,b in f.values())
    return {"f":f,"negative":negate(f),"psi":psi,"scale":scale,
            "bounds":bounds,"L2_separation_squared":4*inner(f,f),
            "sup_separation":-2*at0,
            "area_gap_all_masks":2*eta*scale,
            "intensity_gap_all_masks":4*eta*scale}


def null_vector(rows,columns):
    """Exact nonzero rational kernel vector, or None if the frame is full."""
    M=[[F(v) for v in row] for row in rows]
    if any(len(row)!=columns for row in M):
        raise ValueError("wrong number of variables")
    piv=[]
    for i in range(columns):
        k=len(piv)
        pivot=next((j for j in range(k,len(M)) if M[j][i]),None)
        if pivot is None:
            continue
        M[k],M[pivot]=M[pivot],M[k]
        M[k]=[v/M[k][i] for v in M[k]]
        for j,row in enumerate(M):
            if j!=k:
                M[j]=[x-row[i]*y for x,y in zip(row,M[k])]
        piv.append(i)
    col=next((j for j in range(columns) if j not in piv),None)
    if col is None:
        return None
    x=[F(0)]*columns
    x[col]=F(1)
    for k,i in enumerate(piv):
        x[i]=-M[k][col]
    return tuple(x)


def exact_mask_null(masks,first=2,stop=12,curvature=F(1,32)):
    """One finite-band blind profile for a supplied fixed (possibly replayed) list."""
    if first<2 or first%2 or stop<first or stop%2 or not 0<F(curvature)<=F(1,16):
        raise ValueError("positive even endpoints and small positive curvature")
    modes=tuple(range(first,stop+1,2))
    rows=[tuple(v for n in modes for v in profile(g).get(n,(0,0))) for g in masks]
    x=null_vector(rows,2*len(modes))
    if x is None:
        return None
    f={n:(x[2*j],x[2*j+1]) for j,n in enumerate(modes)}
    D=max(derivative_bounds(f))
    return profile({n:(a*F(curvature)/D,b*F(curvature)/D) for n,(a,b) in f.items()})


def bending_mask(u):
    """Weight w=u+u'' in the active Minkowski area polarization."""
    return profile({n:((1-n*n)*a,(1-n*n)*b) for n,(a,b) in profile(u).items()})


def support_quadratic(u):
    """Signed algebraic area Q(u)=(mean(u^2-u'^2))/2, not always a body."""
    return inner(u,bending_mask(u))/2


def minkowski_normalized_area(body,mask=None,*,require_convex=True):
    """Normalized area after ADDING a convex mask of support 1+u.
    
    The unknown body's support is 1+f. Thus the observed sum is 2+f+u.
    mask={} is the disk reference, not absence of a convex summand.
    """
    f,u=profile(body),profile(mask or {})
    if require_convex:
        for x in (f,u):
            A,B,C=derivative_bounds(x)
            if not A+C<1:
                raise ValueError("unable to certify positive support curvature")
    v=combine(f,u)
    return F(2)+2*v.get(0,(0,0))[0]+support_quadratic(v)


def minkowski_to_coefficient(Y_ref,Y_u,n,eta=F(1,32),sine=False):
    """Recover one support Fourier coordinate from the two active areas."""
    u=cosine_or_sine_mask(n,eta,sine)
    if n==1:
        raise ValueError("translation never changes Minkowski area")
    q=max(u[n])*(1-n*n)
    ell=F(Y_u)-F(Y_ref)-support_quadratic(u)-2*u.get(0,(0,0))[0]
    return ell/q if n==0 else 2*ell/q


def minkowski_localized_witness(N,twice_s=5,kappa=F(1,6**5*32),eta=F(1,32)):
    """Pair +/-f invisible to all allowed Minkowski masks at bounded noise."""
    w=localized_witness(N,twice_s,kappa,eta)
    kappa,eta=F(kappa),F(eta)
    power=twice_s+1
    scale=kappa/(N**(power//2)*(_ceil_sqrt(N) if power%2 else 1))
    f={n:(scale*a,F(0)) for n,(a,b) in w["psi"].items()}
    bounds=derivative_bounds(f)
    if max(bounds)>F(1,16):
        raise ValueError("kappa too large for certified physical pair")
    return {"f":f,"negative":negate(f),"scale":scale,
            "bounds":bounds,"L2_separation_squared":4*inner(f,f),
            "sup_separation":2*sum(a for a,b in f.values()),
            "area_gap_all_masks":4*eta*scale,
            "intensity_gap_all_masks":20*eta*scale}


def exact_minkowski_mask_null(masks,first=2,stop=12,curvature=F(1,32)):
    return exact_mask_null([bending_mask(u) for u in masks],first,stop,curvature)


if __name__=="__main__":
    f={2:(F(1,600),F(1,900)),4:(F(-1,2000),F(0))}
    eta=F(1,32)
    Y=normalized_area(f)
    print(solve_area_profile(Y,[(n,s,eta,normalized_area(f,cosine_or_sine_mask(n,eta,s)))
                               for n in (2,4) for s in (False,True)]))
    w=localized_witness(16)
    print("all-mask intensity bound",w["intensity_gap_all_masks"],
          "vs exact radial uniform separation",w["sup_separation"])

"""A314: quadratic-transcript certificates for real active volume experiments.

Exact standard-library Fraction arithmetic. All volumes are V/vol(B).
General bounds use sphere norms supplied by the caller. The exact example
backend is a centrally even diagonal-quadratic profile restricted to a sphere;
it is intentionally not a general high-dimensional convex volume engine.
"""
from fractions import Fraction as F
from math import comb
from functools import lru_cache


def proxy_certificate(d,op,b,Y_base,eta,L2_sq,grad_sq=0,f_sup=0,A_sup=0,linear=0):
    """Return simulated value and error bound covering +/- f.

    Hypotheses: 2<=b<=3; actual mask u has max C^2 norm <=eta;
    mean(f)=0; an orthogonal symmetry sends f to -f; ||f||C^2<=1/16.
    Y_base=Y(b+u); L2_sq and grad_sq are EXACT squared norms; f_sup and
    A_sup bound |f| and ||nabla^2 f+f I||; linear bounds |DY(b+u)[f]|.
    The output intensity error bound applies to a single same fake reading
    for both actual intensity values, not just a bound on their difference.
    """
    if type(d) is not int or d<2 or op not in ("radial","minkowski"):
        raise ValueError("d>=2 and named operation")
    b,Y,eta,L,G,f,A,lin=map(F,(b,Y_base,eta,L2_sq,grad_sq,f_sup,A_sup,linear))
    if not 2<=b<=3 or not 0<=eta<=F(1,16) or min(Y,L,G,f,A,lin)<0:
        raise ValueError("physical offset, small nonnegative mask, positive norms")
    m=d-1
    mask=quartic=F(0)
    if op=="radial":
        proxy=Y+F(d*(d-1),2)*b**(d-2)*L
        if d>=3:
            mask=F(d*(d-1)*(d-2)*4**(d-3),2)*eta*L
        if d>=4:
            quartic=F(d*(d-1)*comb(d-2,2)*4**(d-4),12)*f*f*L
    else:
        proxy=Y+F(d,2)*b**(d-2)*(m*L-G)
        if d>=3:
            mask=d*m*(m-1)*4**(m-2)*eta*(L+G)
        if d>=4:
            quartic=F(d*m*comb(m-1,2)*4**(m-3),12)*A*A*(L+G)
    err=lin+mask+quartic
    return {"volume_proxy":proxy,"intensity_proxy":proxy*proxy,
            "volume_error":err,"intensity_error":err*(4**d+abs(proxy)),
            "mask_error":mask,"even_tail":quartic,"linear":lin}


def _add(a,b):
    out=a.copy()
    for k,x in b.items():
        out[k]=out.get(k,F(0))+x
    return {k:x for k,x in out.items() if x}


def _scale(a,c):
    return {k:v*F(c) for k,v in a.items() if v*c}


def _mul(a,b):
    x={}
    for i,u in a.items():
        for j,v in b.items():
            k=tuple(p+q for p,q in zip(i,j))
            x[k]=x.get(k,F(0))+u*v
    return {k:v for k,v in x.items() if v}


def _pow(a,q,d):
    y={(0,)*d:F(1)}
    for _ in range(q):
        y=_mul(y,a)
    return y


@lru_cache(maxsize=4096)
def sphere_square_moment(k):
    """E prod_i x_i^(2*k_i) under sphere probability."""
    out=F(1); j=0;d=len(k)
    for p in k:
        for a in range(p):
            out*=F(1+2*a,d+2*j)
            j+=1
    return out


def _mean(poly):
    return sum((v*sphere_square_moment(k) for k,v in poly.items()),F(0))


def _curve(b,a):
    d=len(a)
    x={(0,)*d:F(b)}
    for i,v in enumerate(a):
        if v:
            x[tuple(int(j==i) for j in range(d))]=F(v)
    return x


def _curvature_det(b,a):
    """det of tangential A_h, from diagonal B and |x|=1."""
    d=len(a)
    minus=_curve(0,tuple(-v for v in a))
    D=tuple(_add(_curve(b+2*v,(0,)*d),minus) for v in a)
    total={}
    for i in range(d):
        out=_curve(0,tuple(int(j==i) for j in range(d)))
        for j in range(d):
            if i!=j:
                out=_mul(out,D[j])
        total=_add(total,out)
    return total


def quadratic_volume(b,a,op):
    """True normalized volume of h or rho = b+sum a_i*x_i^2."""
    a=tuple(map(F,a))
    d=len(a)
    if d<2 or b<=3*max(map(abs,a)):
        raise ValueError("simple sufficient convexity check failed")
    h=_curve(b,a)
    if op=="radial":
        return _mean(_pow(h,d,d))
    if op=="minkowski":
        return _mean(_mul(h,_curvature_det(b,a)))
    raise ValueError("named operation required")


def quadratic_linear(b,u,f,op):
    """Exact first variation of the masked normalized volume, in direction f."""
    u,f=tuple(map(F,u)),tuple(map(F,f))
    d=len(f)
    if len(u)!=d:
        raise ValueError("coordinate counts disagree")
    p=_curve(0,f)
    if op=="radial":
        return d*_mean(_mul(p,_pow(_curve(b,u),d-1,d)))
    if op=="minkowski":
        return d*_mean(_mul(p,_curvature_det(b,u)))
    raise ValueError("named operation required")


def quadratic_stats(f):
    """Exact norms and rigorous C^2 bounds, diagonal quadratic restriction."""
    f=tuple(map(F,f))
    d=len(f)
    p=_curve(0,f)
    S=_mean(_mul(p,p))
    G=4*(_mean(_curve(0,tuple(v*v for v in f)))-S)
    M=max(map(abs,f))
    return {"L2_sq":S,"grad_sq":G,"sup":M,"curvature_sup":3*M,"C2_sup":4*M}


def noise_floor(pieces,base,cap=F(1,16)):
    """Combine exact alternative checks for a list of allowed next masks.

    Each piece is an intensity-proxy certificate dictionary. Returns maxima
    over the list, useful for a replayed strategy. The theorem's infinite
    mask bound comes from the uniform mathematical norm conditions.
    """
    if not pieces or not 0<F(cap)<=F(1,16):
        raise ValueError("nonempty replayed query list and valid cap")
    return {"base":F(base),"max_intensity_certificate":
            max(p["intensity_error"] for p in pieces)}


if __name__=="__main__":
    d=4
    b=F(5,2)
    f=(F(1,400),F(-1,400),F(0),F(0))
    S=quadratic_stats(f)
    for op in ("radial","minkowski"):
        Y=quadratic_volume(b,(0,)*d,op)
        print(op,proxy_certificate(d,op,b,Y,0,S["L2_sq"],S["grad_sq"],
                                   S["sup"],S["curvature_sup"]))

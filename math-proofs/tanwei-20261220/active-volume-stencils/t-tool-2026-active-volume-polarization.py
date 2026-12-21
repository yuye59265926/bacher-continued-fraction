"""A313: exact active-volume polarization. Python standard library.

The mixed extractor works for ANY shape observed in the stated model.
The exact volume simulator and inverse mask here are for zonal polynomial
examples, not a general spherical elliptic PDE solver. Values accepted by
extract_mixed are normalized V/vol(B), NOT their squared intensities.
"""
from fractions import Fraction as F
from functools import lru_cache


def poly(values):
    values=[F(a) for a in values]
    while values and not values[-1]:
        values.pop()
    return tuple(values)


def plus(u,v):
    out=[F(0)]*max(len(u),len(v))
    for w in (u,v):
        for j,a in enumerate(w):
            out[j]+=a
    return poly(out)


def scale(u,c):
    return poly(F(c)*a for a in u)


def times(u,v):
    if not u or not v:
        return ()
    x=[F(0)]*(len(u)+len(v)-1)
    for i,a in enumerate(u):
        for j,b in enumerate(v):
            x[i+j]+=a*b
    return poly(x)


def power(u,n):
    x=(F(1),)
    for _ in range(n):
        x=times(x,u)
    return x


def deriv(u):
    return poly(j*u[j] for j in range(1,len(u)))


def coeff(u,k):
    return u[k] if k<len(u) else F(0)


def lagrange(nodes,k):
    nodes=tuple(map(F,nodes))
    if len(set(nodes))!=len(nodes) or k>=len(nodes) or k<0:
        raise ValueError("distinct nodes, coefficient inside interpolation degree")
    res=[]
    for a in nodes:
        p=(F(1),)
        for b in nodes:
            if a!=b:
                p=times(p,(-b/(a-b),1/(a-b)))
        res.append(coeff(p,k))
    return tuple(res)


@lru_cache(maxsize=32)
def extractor(d):
    """d by (d+1) positive-offset grid, rational tensor coefficient weights."""
    if type(d) is not int or d<2:
        raise ValueError("ambient dimension must be integer >=2")
    t=tuple(1+F(j,d-1) for j in range(d))
    h=tuple(-1+F(2*j,d) for j in range(d+1))
    a,b=lagrange(t,d-2),lagrange(h,1)
    W=tuple(tuple(u*v for v in b) for u in a)
    return {"t":t,"lambda":h,"weights":W,
            "supnorm_amplification":sum(abs(w) for row in W for w in row)}


def extract_mixed(d,Y):
    """Read [t^(d-2) lambda] from the d by d+1 normalized-volume matrix."""
    W=extractor(d)["weights"]
    if len(Y)!=d or any(len(row)!=d+1 for row in Y):
        raise ValueError("shape of Y must be (d,d+1)")
    return sum((a*F(v) for w,row in zip(W,Y) for a,v in zip(w,row)),F(0))


@lru_cache(maxsize=2048)
def sphere_moment(k,d):
    """E[x_d^k] on the probability sphere S^(d-1)."""
    if k%2:
        return F(0)
    out=F(1)
    for j in range(k//2):
        out*=F(2*j+1,d+2*j)
    return out


def sphere_mean(p,d):
    return sum((v*sphere_moment(k,d) for k,v in enumerate(p)),F(0))


def zonal_c2_bounds(u):
    """Sufficient bounds for |u|, |nabla u| and spherical Hessian norm."""
    u=poly(u)
    V=sum(map(abs,u),F(0))
    U=deriv(u)
    D=sum(map(abs,U),F(0))
    DD=sum(map(abs,deriv(U)),F(0))
    return (V,D,D+DD)


def zonal_L(g,d):
    """Apply spherical Laplacian plus d-1 to a polynomial in x_d."""
    g=poly(g); gp=deriv(g);m=d-1
    return plus(plus(times((1,0,-1),deriv(gp)),scale(times((0,1),gp),-m)),scale(g,m))


def zonal_inverse_mask(w,d):
    """Exact polynomial g with Lg=w-Pi_1 w and g orthogonal to first harmonics."""
    w=poly(w)
    a=sphere_mean(times((0,1),w),d)*d
    x=plus(w,(F(0),-a))
    U=()
    m=d-1
    for k in range(len(x)-1,-1,-1):
        if k==1:
            continue
        z=coeff(x,k)/(m-k*(k+m-1))
        q=(F(0),)*k+(z,)
        U=plus(U,q)
        x=plus(x,scale(zonal_L(q,d),-1))
    if x:
        raise ArithmeticError("unexpected residual in zonal triangular solve")
    return plus(U,(F(0),-d*sphere_mean(times((0,1),U),d)))


def zonal_volume(h,d,operation):
    """True normalized volume of an admissible zonal radial or support profile."""
    h=poly(h)
    if operation=="radial":
        return sphere_mean(power(h,d),d)
    if operation!="minkowski":
        raise ValueError("radial or minkowski")
    hp=deriv(h);hpp=deriv(hp)
    transverse=plus(h,scale(times((0,1),hp),-1))
    meridian=plus(transverse,times((1,0,-1),hpp))
    return sphere_mean(times(times(h,meridian),power(transverse,d-2)),d)


def exact_table(d,f,g,operation):
    """For small zonal C^2 shape and probe, simulate actual physical volumes."""
    f,g=poly(f),poly(g)
    if max(zonal_c2_bounds(f))>F(1,16) or max(zonal_c2_bounds(g))>F(1,16):
        raise ValueError("cannot certify true convexity in simple C^2 window")
    P=extractor(d)
    return tuple(tuple(zonal_volume(plus(plus((1+t,),f),scale(g,l)),d,operation)
                       for l in P["lambda"]) for t in P["t"])


if __name__=="__main__":
    d=3
    g=poly((0,0,F(1,200)))
    f=poly((F(-1,600),0,F(1,200)))
    for op in ("radial","minkowski"):
        print(op,extract_mixed(d,exact_table(d,f,g,op)))
    print("worst data amplification",extractor(d)["supnorm_amplification"])

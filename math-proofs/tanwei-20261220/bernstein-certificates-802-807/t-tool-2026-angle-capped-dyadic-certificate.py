"""A330: cap the aspect ratio of adaptive Bernstein certificate meshes.
Exact rational coordinates and robust box lower tests. Stdlib only.
See #807 for a sharp uniform bound on its specified weighted-corner class.
"""
from bisect import bisect_left,bisect_right
from collections import defaultdict
from dataclasses import dataclass
from fractions import Fraction as F
from math import comb


def Q(x):
    if not isinstance(x,(int,F)):
        raise TypeError("use int/Fraction, not floats")
    return F(x)


def prepare(poly):
    out={}
    for (i,j),c in poly.items():
        if type(i) is not int or type(j) is not int or min(i,j)<0:
            raise ValueError("invalid monomial exponents")
        c=Q(c)
        if c:
            out[i,j]=c
    return out


def box_lower(poly,rect):
    """A common lower bound for all D-Bernstein coefficients on every
    triangle inscribed in rect, for every fixed D>=degree(poly).
    """
    x,z,y,w=map(Q,rect)
    if x>=z or y>=w:
        raise ValueError("need positive box widths")
    coeff=defaultdict(F)
    for (i,j),c in prepare(poly).items():
        for a in range(i+1):
            u=c*comb(i,a)*x**(i-a)*(z-x)**a
            for b in range(j+1):
                coeff[a,b]+=u*comb(j,b)*y**(j-b)*(w-y)**b
    return coeff.pop((0,0),F(0))+sum(min(v,F(0)) for v in coeff.values())


def clip_boundary_window(a,b,X,Y,delta,D,r):
    """Clip base and off-axis vertex independently for the lower-bound probe.
    Input boundary window [delta,2*delta] must meet [a,b] in positive length.
    Returns ordered subtriangle and Bernstein index (D-r-1,r,1).
    """
    a,b,X,Y,delta=map(Q,(a,b,X,Y,delta))
    if not (0<=a<b and X>0 and Y>=0 and delta>0 and D>=r+1):
        raise ValueError("bad triangle/window")
    if max(a,delta)>=min(b,2*delta):
        raise ValueError("boundary segment does not cover a positive window part")
    t=min(F(1),delta/abs(Y-a)) if Y!=a else F(1)
    return ((F(0),a),(F(0),min(b,a+delta)),(t*X,a+t*(Y-a))), (D-r-1,r,1)


def x_exponent(d,r,cap):
    return min(r*d,d+cap)


def bounds(cell,r,cap):
    d,i,j=cell
    N,M=1<<x_exponent(d,r,cap),1<<d
    return (F(i,N),F(i+1,N),F(j,M),F(j+1,M))


def kids(cell,r,cap):
    d,i,j=cell
    m=1<<(x_exponent(d+1,r,cap)-x_exponent(d,r,cap))
    return tuple((d+1,m*i+s,2*j+t) for s in range(m) for t in (0,1))


@dataclass(frozen=True)
class CappedCover:
    r:int
    cap:int
    leaves:tuple
    internal:tuple


def build(poly,eps,r,cap,max_depth=40):
    """Build raw dyadic rectangle cover; cap=log2(max h/w).
    On depth cap failure raises RuntimeError, not a negative certificate.
    """
    if type(r) is not int or type(cap) is not int or r<2 or cap<0:
        raise ValueError("require integer r>=2, cap>=0")
    eps=Q(eps)
    if eps<0 or max_depth<0:
        raise ValueError("invalid shift or depth")
    p=prepare(poly)
    todo=[(0,0,0)]
    inner=[];leaf=[]
    while todo:
        c=todo.pop()
        if box_lower(p,bounds(c,r,cap))+eps>=0:
            leaf.append(c)
        elif c[0]<max_depth:
            inner.append(c)
            todo.extend(reversed(kids(c,r,cap)))
        else:
            raise RuntimeError("depth cap; does not refute existence of certificate")
    return CappedCover(r,cap,tuple(leaf),tuple(inner))


def balance(mesh):
    """Add the same-level one-cell halo around every raw internal box."""
    r,cap=mesh.r,mesh.cap
    inner=set()
    for d,i,j in mesh.internal:
        N,M=1<<x_exponent(d,r,cap),1<<d
        inner.update((d,x,y)
                     for x in range(max(0,i-1),min(i+2,N))
                     for y in range(max(0,j-1),min(j+2,M)))
    seen=set()
    todo=[(0,0,0)]; leaf=[]
    while todo:
        c=todo.pop()
        if c in inner:
            seen.add(c)
            todo.extend(reversed(kids(c,r,cap)))
        else:
            leaf.append(c)
    if seen!=inner:
        raise ValueError("input internal set not ancestor-closed")
    return CappedCover(r,cap,tuple(leaf),tuple(sorted(inner)))


def triangles(mesh):
    """Conforming center fans anticipating all hanging vertices."""
    rects=[bounds(c,mesh.r,mesh.cap) for c in mesh.leaves]
    Hor,Ver=defaultdict(set),defaultdict(set)
    for x,z,y,w in rects:
        for X in (x,z):
            for Y in (y,w):
                Hor[Y].add(X);Ver[X].add(Y)
    Hor={k:sorted(v) for k,v in Hor.items()}
    Ver={k:sorted(v) for k,v in Ver.items()}
    def between(L,a,b):
        return L[bisect_left(L,a):bisect_right(L,b)]
    for x,z,y,w in rects:
        walk=([(a,y) for a in between(Hor[y],x,z)[:-1]]
              +[(z,b) for b in between(Ver[z],y,w)[:-1]]
              +[(a,w) for a in between(Hor[w],x,z)[:0:-1]]
              +[(x,b) for b in between(Ver[x],y,w)[:0:-1]])
        ctr=((x+z)/2,(y+w)/2)
        for i,a in enumerate(walk):
            yield (ctr,a,walk[(i+1)%len(walk)])


def angle_sine_lower(r,cap):
    """Common lower bound on sine of any final angle after balance."""
    return F(1,1<<(r+cap+2))


if __name__=="__main__":
    f={(2,0):1,(1,2):-2,(0,4):2}
    e=F(1,2**20)
    for a in (0,2,4,8):
        raw=build(f,e,2,a)
        final=balance(raw)
        print("cap exponent",a,"raw",len(raw.leaves),
              "conforming",sum(1 for _ in triangles(final)))

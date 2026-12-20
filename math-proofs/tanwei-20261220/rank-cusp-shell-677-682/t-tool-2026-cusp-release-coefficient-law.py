"""A203: exact Hall release certificates + small zonotope coefficient tables.

A pool contains rational spanning vectors of a slot's direction space.
release_masks emits positive masks from the exact rank criterion. This is
an exponential certifier for small d, not a polynomial-time optimizer.
For centered segment/zonotope fixtures, table coefficients are a+b*pi
encoded as (a,b) of Fractions. No approximate square roots accepted there.
"""
from fractions import Fraction as F
from itertools import combinations,product
from math import isqrt


def rank(vectors,d):
    a=[[F(x) for x in v] for v in vectors]
    if any(len(v)!=d for v in a):
        raise ValueError("inconsistent ambient dimension")
    r=0
    for j in range(d):
        k=next((k for k in range(r,len(a)) if a[k][j]),None)
        if k is None:
            continue
        a[r],a[k]=a[k],a[r]
        p=a[r][j]
        for k in range(r+1,len(a)):
            c=a[k][j]/p
            for i in range(j+1,d):
                a[k][i]-=c*a[r][i]
        r+=1
    return r


def hall_witness(pools):
    """Return (deficient index tuple, rank) or None if independently selectable."""
    d=len(pools)
    if not d:
        raise ValueError("must give >=1 slot")
    for k in range(1,d+1):
        for I in combinations(range(d),k):
            r=rank([v for i in I for v in pools[i]],d)
            if r<k:
                return I,r
    return None


def release_masks(ordinary,quadratic):
    """Index tuples including empty when the true vertex atom is positive."""
    if len(ordinary)!=len(quadratic) or not len(ordinary):
        raise ValueError("paired ordinary and quadratic range bases required")
    d=len(ordinary)
    for k in range(d+1):
        for S in combinations(range(d),k):
            if hall_witness([quadratic[i] if i in S else ordinary[i] for i in range(d)]) is None:
                yield S


def dot(a,b):
    return sum(F(x)*F(y) for x,y in zip(a,b))


def cross(a,b):
    a,b=map(F,a),map(F,b)
    x,y,z=a
    u,v,w=b
    return y*w-z*v,z*u-x*w,x*v-y*u


def sqrt_q(x):
    x=F(x)
    a,b=isqrt(x.numerator),isqrt(x.denominator)
    if a*a!=x.numerator or b*b!=x.denominator:
        raise ValueError("fixture needs rational lengths and cross lengths")
    return F(a,b)


def length(v):
    return sqrt_q(dot(v,v))


def segment_profile_2(v,w,A,B):
    """H2(h_[-v,v]+Q_A, h_[-w,w]+Q_B; B_R). Inputs A,B assumed PSD."""
    if len(v)!=2 or len(w)!=2 or any(len(M)!=2 or any(len(row)!=2 for row in M) for M in (A,B)):
        raise ValueError("two-dimensional fixture required")
    v,w=[F(x) for x in v],[F(x) for x in w]
    D=lambda M,N:(F(M[0][0])*F(N[1][1])+F(M[1][1])*F(N[0][0])
                   -F(M[0][1])*F(N[1][0])-F(M[1][0])*F(N[0][1]))/2
    def first(p,M):
        n=(-p[1],p[0])
        return 2*dot(n,[dot(row,n) for row in M])/length(p) if any(p) else F(0)
    return {(): (2*abs(v[0]*w[1]-v[1]*w[0]),F(0)),
            (0,):(first(w,A),F(0)), (1,):(first(v,B),F(0)),
            (0,1):(F(0),D(A,B))}


def isotropic_zonotope_profile_3(pools):
    """Three centered [-v,v] zonotopes; all quadratic Hessians are I_3."""
    if len(pools)!=3 or any(len(v)!=3 for G in pools for v in G):
        raise ValueError("three 3D generator pools required")
    out={}
    for k in range(4):
        for S in combinations(range(3),k):
            I=[i for i in range(3) if i not in S]
            if k==0:
                out[S]=(F(4,3)*sum(abs(dot(a,cross(b,c))) for a,b,c in product(*pools)),F(0))
            elif k==1:
                out[S]=(F(4,3)*sum(length(cross(v,w)) for v,w in product(*(pools[i] for i in I))),F(0))
            elif k==2:
                out[S]=(F(0),F(2,3)*sum(length(v) for v in pools[I[0]]))
            else:
                out[S]=(F(0),F(4,3))
    return out


if __name__=="__main__":
    e1,e2=(1,0),(0,1)
    P=segment_profile_2(e1,e2,((1,0),(0,0)),((1,0),(0,0)))
    Q=segment_profile_2(e1,e2,((F(1,2),F(1,2)),)*2,((F(1,2),F(1,2)),)*2)
    assert P[()]==Q[()]==(2,0)
    assert (P[(0,)][0],P[(1,)][0])==(2,0)
    assert (Q[(0,)][0],Q[(1,)][0])==(1,1)
    assert P[(0,1)]==Q[(0,1)]==(0,0)
    assert list(release_masks([[e1],[e2]],[[e1],[e1]]))==[(),(0,)]
    print("A203: exact true atom and same radial/different release example passed")

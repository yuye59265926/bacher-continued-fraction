"""No-loss rank-two factor compression and binary global refresh certificates.

compress(slices): positive weighted probability rays, one list per current
label, normalized jointly. Pair margins must be symmetric and positive.
Each triple slice must have ordinary rank at most two, as checked here by
affine collinearity of its supplied probability rays. Builds at most 2 states per label;
its canonical reversible HMM floor dominates every reversible realization
using the supplied factors. No optimization of actual mixing time.

binary_interval(triples,bits): rational enclosure of the best stationary
refresh floor across ALL ordinary reversible realizations of the supplied
canonical binary order<=2 law. Positive pair margins required.

    python rank_two_refresh.py demo
    python rank_two_refresh.py compress factors.json
    python rank_two_refresh.py binary triples.json --bits 40

Use integers or rational strings. Python stdlib only.
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import product
import json


def _rays(slices):
    m=len(slices)
    if not m or any(not v for v in slices):
        raise ValueError("each active label needs a factor")
    factors=tuple(tuple((Q(w),tuple(map(Q,r))) for w,r in rows) for rows in slices)
    if any(w<=0 or len(r)!=m or min(r)<0 or sum(r)!=1 for rows in factors for w,r in rows):
        raise ValueError("invalid probability factor")
    z=sum(w for a in factors for w,r in a)
    return tuple(tuple((w/z,r) for w,r in a) for a in factors)


def _pairs(F):
    p=tuple(tuple(sum(w*r[b] for w,r in a) for b in range(len(F))) for a in F)
    if any(p[a][b]<=0 or p[a][b]!=p[b][a] for a,b in product(range(len(F)),repeat=2)):
        raise ValueError("pair masses must be symmetric and positive")
    return p


def triples(F):
    m=len(F)
    return tuple(tuple(tuple(sum(w*r[a]*r[b] for w,r in S) for b in range(m))
                       for a in range(m)) for S in F)


def _line_compress(rows):
    total=sum(w for w,r in rows)
    r0=rows[0][1]
    r1=next((r for w,r in rows if r!=r0),None)
    if r1 is None:
        return ((total,r0),)
    j=next(i for i in range(len(r0)) if r0[i]!=r1[i])
    slope=tuple((b-a)/(r1[j]-r0[j]) for a,b in zip(r0,r1))
    def ray(t):
        return tuple(x+(t-r0[j])*b for x,b in zip(r0,slope))
    if any(ray(r[j])!=r for w,r in rows):
        raise ValueError("slice probability factors are not affinely collinear")
    avg=sum(w*r[j] for w,r in rows)/total
    var=sum(w*(r[j]-avg)**2 for w,r in rows)/total
    a=avg-min(r[j] for w,r in rows)
    b=max(r[j] for w,r in rows)-avg
    u=(a+var/b)/2
    v=var/u
    return ((total*v/(u+v),ray(avg-u)),(total*u/(u+v),ray(avg+v)))


def compress(slices):
    F=_rays(slices)
    p=_pairs(F)
    G=tuple(_line_compress(a) for a in F)
    if triples(F)!=triples(G) or _pairs(G)!=p:
        raise ArithmeticError("factor compression lost prescribed moments")
    states=tuple((a,w,r) for a,rows in enumerate(G) for w,r in rows)
    transition=tuple(tuple(r[b]*v*s[a]/p[a][b] for b,v,s in states) for a,w,r in states)
    floor=min(r[b]*s[a]/p[a][b] for a,w,r in states for b,v,s in states)
    return dict(slices=G,pairs=p,triples=triples(G),P=transition,
                pi=tuple(w for a,w,r in states),labels=tuple(a for a,w,r in states),
                rays=tuple(r for a,w,r in states),alpha=floor)


def _sign(x):
    return (x>0)-(x<0)


def _quad(a,b,r):
    if not b or not r:
        return _sign(a)
    if not a or _sign(a)==_sign(b):
        return _sign(b)
    comparison=_sign(a*a-b*b*r)
    return comparison*_sign(a)


def _biquad(c,r,s):
    a,b,d,e=c
    l,h=_quad(a,b,r),_quad(d,e,r)
    if not h or not s:
        return l
    if not l or l==h:
        return h
    comparison=_quad(a*a+b*b*r-s*(d*d+e*e*r),2*(a*b-s*d*e),r)
    return comparison*l


def _outer(u,v):
    return tuple(a*b for b in v for a in u)


def binary_data(D):
    D=tuple(tuple(tuple(map(Q,row)) for row in M) for M in D)
    if len(D)!=2 or any(len(M)!=2 or any(len(row)!=2 or min(row)<0 for row in M)
                        or M[0][1]!=M[1][0] for M in D):
        raise ValueError("need two symmetric nonnegative 2x2 triple tables")
    p=tuple(tuple(sum(row) for row in M) for M in D)
    if min(p[0]+p[1])<=0 or p[0][1]!=p[1][0] or sum(p[0]+p[1])!=1:
        raise ValueError("pair masses must be normalized, symmetric and positive")
    mass=tuple(sum(row) for row in p)
    mu=tuple(p[i][1]/mass[i] for i in range(2))
    var=tuple(D[i][1][1]/mass[i]-mu[i]**2 for i in range(2))
    if min(var)<0 or any(v>u*(1-u) for v,u in zip(var,mu)):
        raise ValueError("binary slices must be completely positive")
    return dict(pairs=p,means=mu,variances=var)


def binary_feasible(B,alpha):
    z=Q(alpha)
    if not 0<=z<=1:
        raise ValueError("alpha outside [0,1]")
    if z==0:
        return True
    p,M,V=B["pairs"],B["means"],B["variances"]
    # j=0 uses the low endpoint deviation for label 0; j=1 the high one for label 1.
    points=[]
    for A,u,var,rad in ((1-M[0],M[0],V[0],z*p[0][0]),
                         (M[1],1-M[1],V[1],z*p[1][1])):
        if not var:
            if rad>A*A:
                return False
            points.append(((u,0),(1,0),rad))
        else:
            threshold=A-var/u
            if threshold<=0 or rad>=threshold*threshold:
                return False
            points.append(((u*A-var,-u),(A,-1),rad))
    (u,U,r),(v,V,s)=points
    c=tuple(a-z*p[0][1]*b for a,b in zip(_outer(u,v),_outer(U,V)))
    return _biquad(c,r,s)>=0


def binary_interval(D,bits=40):
    if not isinstance(bits,int) or bits<1:
        raise ValueError("bits must be positive")
    B=binary_data(D)
    if any(v==u*(1-u) for u,v in zip(B["means"],B["variances"])):
        return Q(0),Q(0)
    if binary_feasible(B,1):
        return Q(1),Q(1)
    lo,hi=Q(0),Q(1)
    for _ in range(bits):
        x=(lo+hi)/2
        if binary_feasible(B,x):
            lo=x
        else:
            hi=x
    return lo,hi


def demo():
    F=[[(Q(1,6),(x,1-x)) for x in (Q(1,10),Q(1,3),Q(2,3))],
       [(Q(1,2),(Q(19,30),Q(11,30)))]]
    M=compress(F)
    return dict(global_binary_interval=binary_interval(M["triples"]),compressed=M)


def main():
    c=ArgumentParser(description=__doc__)
    c.add_argument("mode",choices=("demo","compress","binary"))
    c.add_argument("file",nargs="?")
    c.add_argument("--bits",type=int,default=40)
    a=c.parse_args()
    try:
        if a.mode=="demo" and a.file is None:
            result=demo()
        elif a.mode in ("compress","binary") and a.file is not None:
            with open(a.file,encoding="utf-8") as f:
                Z=json.load(f,parse_float=str)
            result=compress(Z) if a.mode=="compress" else binary_interval(Z,a.bits)
        else:
            raise ValueError("use demo without a file; other modes require a JSON file")
        print(json.dumps(result,default=str))
    except (ValueError,OSError) as e:
        c.error(str(e))


if __name__=="__main__":
    main()

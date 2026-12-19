#!/usr/bin/env python3
"""Exact certificates for one-distribution algebraic projection level sets.

  python3 projective_radial_patch.py --example
  python3 projective_radial_patch.py < input.json > certificate.json
  python3 projective_radial_patch.py --verify < certificate.json

The input gives a rational diagonal metric, an even homogeneous polynomial,
one nonzero zero direction, a half-moment order strictly below half the
polynomial degree, and a rational TV target. Optional directions are checked
exactly against the whole projection level set proved from the certificate.
The determinant example uses raw upper-triangular coordinates of Sym(3).
"""
import argparse
from fractions import Fraction as F
from math import factorial, prod
import json
import sys
if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)


def fr(x):
    if type(x) not in (F,int,str):
        raise ValueError("exact integers or fraction strings required")
    return F(x)


def parse(spec):
    w=tuple(fr(x) for x in spec["metric"])
    d=len(w)
    if not 2<=d<=18 or min(w)<1:
        raise ValueError("metric dimension 2..18, weights at least one")
    Q={}
    for row in spec["polynomial"]:
        e=tuple(row["powers"])
        if len(e)!=d or any(type(i) is not int or i<0 for i in e):
            raise ValueError("bad exponent tuple")
        Q[e]=Q.get(e,0)+fr(row["coefficient"])
    Q={e:c for e,c in Q.items() if c}
    degrees={sum(e) for e in Q}
    if len(degrees)!=1:
        raise ValueError("polynomial must be nonzero and homogeneous")
    q=degrees.pop()
    if not 2<=q<=16 or q%2:
        raise ValueError("supported homogeneous even degree 2..16")
    m=spec["moment_order_half"]
    if type(m) is not int or not 0<=2*m<q:
        raise ValueError("need nonnegative half-order with 2*m < degree")
    eta=fr(spec["tv_target"])
    if not 0<eta<=1:
        raise ValueError("TV target in (0,1]")
    witness=direction(spec["zero_direction"],d)
    if evaluate(Q,witness):
        raise ValueError("one nonzero zero direction required")
    return w,Q,q,m,eta


def direction(xs,d):
    xs=tuple(fr(x) for x in xs)
    if len(xs)!=d or not any(xs):
        raise ValueError("bad nonzero direction")
    return xs


def evaluate(P,x):
    return sum(a*prod(t**e for e,t in zip(ex,x)) for ex,a in P.items())


def constants(w,Q,q):
    d=len(w); L=sum(map(abs,Q.values())); W=sum(w)
    C=2*L*F(d+3*q+4,d+q)
    c=sum(a*a*prod(F(factorial(t))/v**t for t,v in zip(e,w))
          for e,a in Q.items())
    G=L*(1+W)**(q+1)*(L+C*W**((q+2)//2))*prod(range(2*q+5,3*q+5))
    return C,c,G


def solve(A,b):
    rows=[list(row)+[y] for row,y in zip(A,b)]
    for i in range(len(rows)):
        t=next((t for t in range(i,len(rows)) if rows[t][i]),None)
        if t is None:
            raise ValueError("singular moment matrix")
        rows[t],rows[i]=rows[i],rows[t]
        a=rows[i][i]
        rows[i]=[x/a for x in rows[i]]
        for j in range(len(rows)):
            if j!=i and rows[j][i]:
                a=rows[j][i]
                rows[j]=[x-a*y for x,y in zip(rows[j],rows[i])]
    return [row[-1] for row in rows]


def radial_int(l,u,p):
    return (u**p-l**p)/p


def verify(z):
    spec=z["spec"]
    w,Q,q,m,eta=parse(spec)
    d=len(w);C,c,G=constants(w,Q,q)
    for key,val in [("h_radial_coefficient",C),("origin_value",c),
                    ("coefficient_bound",G),("negative_core_height",c/4)]:
        if fr(z[key])!=val:
            raise ValueError("derived constant mismatch: "+key)
    B=fr(z["base_height"]);e=fr(z["core_radius"]);a=c/4
    if B<max(2*G,G/eta) or not 0<e<=F(1,4) or 2*G*e**2>c:
        raise ValueError("positivity bounds fail")
    R=[];last=F(0)
    for row in z["annuli"]:
        l,u,b=(fr(row[key]) for key in ("lo","hi","height"))
        if not F(1,2)<=l<u<=F(3,4) or last>=l or abs(b)>G/2:
            raise ValueError("bad annulus bounds")
        R.append((l,u,b));last=u
    if len(R)!=m+1:
        raise ValueError("wrong annulus count")
    for t in range(m+1):
        p=d+2*t
        if sum(b*radial_int(l,u,p) for l,u,b in R)!=(B+a)*e**p/p:
            raise ValueError("bad moment correction")
    loss=((B+a)*e**d+sum(abs(b)*(u**d-l**d) for l,u,b in R))/B
    if not loss<eta:
        raise ValueError("TV margin fails")
    return {"ok":True,"degree_of_first_anisotropic_moment":q,
            "tv_upper_bound":str((loss+G/B)/2),
            "directions":[not evaluate(Q,direction(x,d)) for x in spec.get("directions",[])]}


def make(spec):
    w,Q,q,m,eta=parse(spec)
    d=len(w);C,c,G=constants(w,Q,q);a=c/4
    B=max(2*G,G/eta)
    bands=[(F(1,2)+F(i,4*(m+1)),F(1,2)+F(2*i+1,8*(m+1))) for i in range(m+1)]
    A=[[radial_int(l,u,d+2*t) for l,u in bands] for t in range(m+1)]
    e=F(1,4)
    while True:
        if 2*G*e**2<=c:
            bs=solve(A,[(B+a)*e**(d+2*t)/(d+2*t) for t in range(m+1)])
            loss=((B+a)*e**d+sum(abs(b)*(u**d-l**d)
                                  for (l,u),b in zip(bands,bs)))/B
            if max(map(abs,bs))<=G/2 and loss<eta:
                break
        e/=2
    z={"spec":spec,"h_radial_coefficient":str(C),"origin_value":str(c),
       "coefficient_bound":str(G),"negative_core_height":str(a),
       "base_height":str(B),"core_radius":str(e),
       "annuli":[{"lo":str(l),"hi":str(u),"height":str(b)}
                  for (l,u),b in zip(bands,bs)]}
    verify(z)
    return z


def example():
    # (a,b,c,u,v,z) stores the 3 diagonals, then x12,x13,x23.
    # det(X)=abc+2uvz-a z^2-b v^2-c u^2; multiply by trace.
    poly={}
    for e,h in [((1,1,1,0,0,0),1),((0,0,0,1,1,1),2),
                ((1,0,0,0,0,2),-1),((0,1,0,0,2,0),-1),
                ((0,0,1,2,0,0),-1)]:
        for i in range(3):
            p=e[:i]+(e[i]+1,)+e[i+1:]
            poly[p]=poly.get(p,0)+h
    return {"metric":[1,1,1,2,2,2],
            "polynomial":[{"powers":list(e),"coefficient":v} for e,v in sorted(poly.items())],
            "moment_order_half":1,"tv_target":"1/100",
            "zero_direction":[1,0,0,0,0,0],
            "directions":[[1,0,0,0,0,0],[1,1,0,0,0,0],
                          [1,1,1,0,0,0],[1,1,-2,0,0,0]]}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    group=p.add_mutually_exclusive_group()
    group.add_argument("--example",action="store_true")
    group.add_argument("--verify",action="store_true")
    args=p.parse_args()
    try:
        out=example() if args.example else (
            verify(json.load(sys.stdin)) if args.verify else make(json.load(sys.stdin)))
        print(json.dumps(out,indent=2))
    except (ValueError,KeyError,TypeError,ZeroDivisionError) as e:
        print(str(e),file=sys.stderr)
        raise SystemExit(2)

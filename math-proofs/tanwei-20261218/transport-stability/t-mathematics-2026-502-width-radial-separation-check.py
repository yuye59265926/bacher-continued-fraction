#!/usr/bin/env python3
"""Author replay for #502 (exact arithmetic, Python standard library)."""
import copy
from fractions import Fraction as F
from itertools import product
from math import factorial, prod
import json
from pathlib import Path
import random
import subprocess
import sys
import uniform_radial_projection_patch as tool


def df(n):  # odd double factorial, including (-1)!!
    return prod(range(1,n+1,2))


def gaussian_moment(e):
    if any(t%2 for t in e):
        return 0
    return prod(df(t-1) for t in e)


def ball_moment(e):
    d=len(e)
    return F(gaussian_moment(e),prod(d+2*j for j in range(1,sum(e)//2+1)))


def orbital(P):
    return sum(c*ball_moment(e) for e,c in P.items())


def linear(w):
    d=len(w)
    return {tuple(int(i==j) for i in range(d)):F(a) for j,a in enumerate(w) if a}


def powers(v,n):
    d=len(next(iter(v)))
    p={(0,)*d:F(1)}
    for _ in range(n):
        p=tool.multiply(p,v)
    return p


def origin_via_gaussian(d,ws,k):
    W=ws+[ws[0]]*(k-len(ws))
    p={(0,)*d:F(1)}
    for w in W:
        p=tool.multiply(p,powers(linear(w),2))
    return (F(factorial(2*k),df(2*k-1)*prod(sum(x*x for x in w) for w in W))
            *sum(a*gaussian_moment(e) for e,a in p.items()))


def all_exp(d,deg):
    if d==1:
        yield (deg,)
    else:
        for i in range(deg+1):
            for e in all_exp(d-1,deg-i):
                yield (i,)+e


def evalp(p,x):
    return sum(a*prod(t**n for t,n in zip(x,e)) for e,a in p.items())


def run(cli=None):
    if cli is None:
        def cli(mode,data=None):
            cmd=[sys.executable,str(Path(tool.__file__))]+([mode] if mode else [])
            p=subprocess.run(cmd,input=None if data is None else json.dumps(data),
                             capture_output=True,text=True)
            return p.returncode,p.stdout
    cert=cli("--example")
    assert cert[0]==0
    sample=json.loads(cert[1])
    cert=cli(None,sample)
    assert cert[0]==0
    assert json.loads(cli("--verify",json.loads(cert[1]))[1])["ok"]

    cfgs=[(d,j,m,eps) for d,j,m,eps in product((3,4,7,12),(1,3,6),
                                                (1,2,4),("1/10","1/100000"))]
    for d,j,m,eps in cfgs:
        C=tool.make(d,j,m,eps)
        out=tool.verify(C)
        assert out["moment_order"]==2*m and F(out["tv_upper_bound"])<F(eps)
        # Recompute normalized radial moments by interval-volume weighting.
        B=F(C["base_height"]); a=F(C["core_negative_height"])
        r=F(C["core_radius"])
        for t in range(m+1):
            p=d+2*t
            signed= B-(B+a)*r**p
            signed+=sum(F(row["height"])*(F(row["hi"])**p-F(row["lo"])**p)
                        for row in C["annuli"])
            assert signed==B
    cfg=tool.make(3,3,2,"1/100")
    for key,value in (("core_radius","1/4"),("core_negative_height","0"),
                      ("base_height","1"),("direction_free_origin_floor","1"),
                      ("derivative_coefficient_bound","1"),("differential_pair_count",2)):
        bad=copy.deepcopy(cfg); bad[key]=value
        assert cli("--verify",bad)[0]==2
    bad=copy.deepcopy(cfg); bad["annuli"][0]["height"]="0"
    assert cli("--verify",bad)[0]==2

    rng=random.Random(502)
    origins=0
    for d,k in product((3,4),(2,3,4)):
        stand=[tuple(int(i==j) for i in range(d)) for j in range(d)]
        tried=[[stand[0]]*k,stand[:min(d,k)],
               [(10**7,i)+(0,)*(d-2) for i in range(k)]]
        for _ in range(12):
            v=[]
            for _ in range(rng.randrange(1,k+1)):
                w=tuple(rng.randrange(-3,4) for _ in range(d))
                v.append(w if any(w) else stand[0])
            tried.append(v)
        for ws in tried:
            got=tool.polynomial(d,ws,k,full=False)[(0,)*d]
            assert got==origin_via_gaussian(d,ws,k)
            assert got>=F(2**(k-1)*factorial(k),(2*k)**(2*k))
            origins+=1
    checks=0
    cases=[
      (3,[(1,0,0),(0,1,0),(0,0,1)],
       [[(0,1,0),(0,0,1)],[(1,0,0),(0,0,1)],[(1,0,0),(0,1,0)]]),
      (3,[(1,1,0),(1,1,1),(1,2,3)],
       [[(1,-1,0),(0,0,1)],[(1,-1,0),(1,0,-1)],[(2,-1,0),(3,0,-1)]]),
      (4,[(1,1,0,0),(1,0,1,0),(1,0,0,1)],
       [[(1,-1,0,0),(0,0,1,0),(0,0,0,1)],
        [(1,0,-1,0),(0,1,0,0),(0,0,0,1)],
        [(1,0,0,-1),(0,1,0,0),(0,0,1,0)]])]
    for d,ws,bases in cases:
        k=3
        g=tool.polynomial(d,ws,k)
        assert sum(map(abs,g.values()))<=int(tool.make(d,3,2,"1/100")[
                                                 "derivative_coefficient_bound"])
        for deg in range(2*k):
            for e in all_exp(d,deg):
                assert orbital(tool.multiply(g,{e:1}))==0
                checks+=1
        for w,basis in zip(ws,bases):
            assert all(sum(x*y for x,y in zip(w,v))==0 for v in basis)
            for deg in range(5,9):  # includes orders not covered by low moments
                for e in all_exp(len(basis),deg):
                    P={(0,)*d:F(1)}
                    for a,v in zip(e,basis):
                        P=tool.multiply(P,powers(linear(v),a))
                    assert orbital(tool.multiply(g,P))==0
                    checks+=1
        C=tool.make(d,3,2,"1/100")
        eps=F(C["core_radius"])
        for x in product((-eps/(d+1),0,eps/(d+1)),repeat=d):
            assert evalp(g,x)>=F(C["direction_free_origin_floor"])/2
            checks+=1
    for d in range(3,30):
        var=F(d*(d+2),(d-1)*(d+1))-F(d*d,(d-1)**2)
        assert var==-F(2*d,(d-1)**2*(d+1))<0
    assert cli(None,{"dimension":2,"max_subspaces":3,"moment_order_half":2,
                     "tv_target":"1/100"})[0]==2
    print(f"{len(cfgs)} common radial certificates, {origins} independent origin checks, "
          f"{checks} polynomial / projection / core checks, 27 strict sphere controls, "
          "8 rejection cases, CLI OK")
    print("minimal example radius =",cfg["core_radius"],
          "; guaranteed negative core numerator =",cfg["core_negative_height"])


if __name__=="__main__":
    run()

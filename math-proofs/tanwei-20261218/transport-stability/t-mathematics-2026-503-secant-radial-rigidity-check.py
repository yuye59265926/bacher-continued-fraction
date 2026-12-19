#!/usr/bin/env python3
"""Exact author replay for #503. Standard library only."""
import copy
from fractions import Fraction as F
from itertools import combinations, product
import json
from math import comb, factorial, prod
from pathlib import Path
import subprocess
import sys
import projective_radial_patch as tool


def pmul(p,q):
    r={}
    for e,a in p.items():
        for f,b in q.items():
            g=tuple(x+y for x,y in zip(e,f))
            r[g]=r.get(g,0)+a*b
    return {e:a for e,a in r.items() if a}


def ppow(p,n,D):
    r={(0,)*D:F(1)}
    for _ in range(n):
        r=pmul(r,p)
    return r


def pplus(p,q,scale=1):
    r=dict(p)
    for e,a in q.items():
        r[e]=r.get(e,0)+scale*a
    return {e:a for e,a in r.items() if a}


def degree_exps(d,m):
    if d==1:
        yield (m,)
    else:
        for i in range(m+1):
            yield from ((i,)+e for e in degree_exps(d-1,m-i))


def ballmoment(e,w):
    if any(a%2 for a in e):
        return F(0)
    d=len(e); half=sum(e)//2
    top=prod(prod(range(1,t,2)) for t in e)
    den=prod(d+2*j for j in range(1,half+1))*prod(x**(i//2) for x,i in zip(w,e))
    return F(top)/den


def int_ball(p,w):
    return sum(a*ballmoment(e,w) for e,a in p.items())


def h_g(w,Q,q):
    D=len(w);zero=(0,)*D
    C,c,G=tool.constants(w,Q,q)
    rad={zero[:i]+(2,)+zero[i+1:]:wi for i,wi in enumerate(w)}
    seed=pplus(Q,ppow(rad,(q+2)//2,D),C)
    h=pmul(ppow(pplus({zero:F(1)},rad,-1),q+1,D),seed)
    g={}
    for e,a in h.items():
        for f,b in Q.items():
            if all(v>=u for v,u in zip(e,f)):
                r=tuple(v-u for v,u in zip(e,f))
                g[r]=g.get(r,0)+a*b*prod(
                    F(factorial(x),factorial(x-y))/wi**y
                    for x,y,wi in zip(e,f,w))
    g={e:v for e,v in g.items() if v}
    assert g[zero]==c and sum(map(abs,g.values()))<=G
    assert int_ball(h,w)>0
    return h,g


def determinant_rank1(u):
    a,b,c=u
    return (a*a,b*b,c*c,a*b,a*c,b*c)


def on_plane(Q,x,y):
    acc={}
    for e,a in Q.items():
        p={(0,0):a}
        for m,u,v in zip(e,x,y):
            p=pmul(p,ppow({(1,0):u,(0,1):v},m,2))
        acc=pplus(acc,p)
    return acc


def rank(R):
    R=[[F(a) for a in row] for row in R]
    r=0
    for j in range(len(R[0])):
        i=next((i for i in range(r,len(R)) if R[i][j]),None)
        if i is None:
            continue
        R[i],R[r]=R[r],R[i]
        v=R[r][j];R[r]=[x/v for x in R[r]]
        for i in range(r+1,len(R)):
            v=R[i][j];R[i]=[a-v*b for a,b in zip(R[i],R[r])]
        r+=1
    return r


def run(cli=None):
    if cli is None:
        def cli(mode,data=None):
            cmd=[sys.executable,str(Path(tool.__file__))]+([mode] if mode else [])
            p=subprocess.run(cmd,input=None if data is None else json.dumps(data),
                             capture_output=True,text=True)
            return p.returncode,p.stdout
    spec=tool.example()
    emp=cli("--example")
    assert emp[0]==0 and json.loads(emp[1])==spec
    make=cli(None,spec)
    assert make[0]==0
    z=json.loads(make[1])
    r=cli("--verify",z)
    result=json.loads(r[1])
    assert r[0]==0 and result["directions"]==[True,True,False,True]
    assert result["degree_of_first_anisotropic_moment"]==4

    fixtures=[spec]
    # General source-independent quadratic, quartic and sixth-degree symbols.
    for d,n,wts in product((2,3,4),(2,4,6),(1,2)):
        Q=[{"powers":[n]+[0]*(d-1),"coefficient":1}]
        if n>=4:
            Q.append({"powers":[n-1,1]+[0]*(d-2),"coefficient":"-2/3"})
        fixtures.append({"metric":[wts]+list(range(1,d)),
                        "polynomial":Q,"zero_direction":[0,1]+[0]*(d-2),
                        "moment_order_half":n//2-1,"tv_target":"1/1001"})
    count=0
    for f in fixtures:
        C=tool.make(f)
        w,Q,q,m,eta=tool.parse(f)
        assert F(tool.verify(C)["tv_upper_bound"])<eta
        # Full signed ball moments independently via normalized shell volumes.
        D=len(w);B=F(C["base_height"]);a=F(C["negative_core_height"])
        e=F(C["core_radius"])
        for t in range(m+1):
            p=D+2*t
            re=B-(B+a)*e**p+sum(F(b["height"])*(F(b["hi"])**p-F(b["lo"])**p)
                                          for b in C["annuli"])
            assert re==B
            count+=1
    w,Q,q,m,eta=tool.parse(spec)
    D=len(w)
    h,g=h_g(w,Q,q)
    actual=int_ball(h,w)
    moment=0
    for k in range(q):
        for e in degree_exps(D,k):
            assert int_ball(pmul(g,{e:1}),w)==0
            moment+=1
    # Exact q-th directional moment identity and positive difference outside.
    diags=spec["directions"]+[[1,3,1,1,-1,2],[3,-1,2,0,0,0]]
    for x in diags:
        lin={tuple(int(i==j) for i in range(D)):w[j]*v for j,v in enumerate(x) if v}
        assert int_ball(pmul(g,ppow(lin,q,D)),w)==factorial(q)*tool.evaluate(Q,x)*actual
        moment+=1
    for k in range(q,8):
        lin={(1,0,0,0,0,0):1}
        assert int_ball(pmul(g,ppow(lin,k,D)),w)==0
        moment+=1

    us=[(1,0,0),(0,1,0),(0,0,1),(1,1,0),(1,0,1),(0,1,1),
        (2,1,-1),(3,1,2),(1,-2,3),(-1,7,4)]
    Vs=[determinant_rank1(u) for u in us]
    assert rank(Vs[:6])==6
    planes=0
    for x,y in combinations(Vs,2):
        assert not on_plane(Q,x,y)
        planes+=1
    # The determinant alone has zero on exactly the rank<=2 cone in Sym(3);
    # det*trace vanishes on extra directions, e.g. the fourth example.
    for x,res in zip(spec["directions"],result["directions"]):
        a,b,c,u,v,z0=x
        assert (a*b*c+2*u*v*z0-a*z0*z0-b*v*v-c*u*u)*(a+b+c)==tool.evaluate(Q,x)
        assert (tool.evaluate(Q,x)==0)==res

    bad=[]
    for key,val in [("core_radius","1/4"),("origin_value","0"),
                    ("negative_core_height","0"),("coefficient_bound","1"),
                    ("h_radial_coefficient","1"),("base_height","1")]:
        b=copy.deepcopy(z);b[key]=val;bad.append(b)
    b=copy.deepcopy(z);b["annuli"][0]["height"]="0";bad.append(b)
    b=copy.deepcopy(z);b["spec"]["zero_direction"]=[1,1,1,0,0,0];bad.append(b)
    b=copy.deepcopy(z);b["spec"]["moment_order_half"]=2;bad.append(b)
    for b in bad:
        assert cli("--verify",b)[0]==2
    print(f"{len(fixtures)} valid certificates, {count} independent spherical moments, "
          f"{moment} exact polynomial moments, {planes} symbolic pair-planes, "
          "rank-six control, 9 rejections and CLI OK")
    print("determinant/trace example:",
          "core radius",z["core_radius"],"negative numerator",z["negative_core_height"],
          "projection tests",result["directions"])


if __name__=="__main__":
    run()

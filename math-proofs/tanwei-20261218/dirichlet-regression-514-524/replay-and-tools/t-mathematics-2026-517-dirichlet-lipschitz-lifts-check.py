#!/usr/bin/env python3
"""Exact tests for inverse obstruction and the generic Kuhn grid lift."""
from fractions import Fraction as F
from contextlib import redirect_stdout
from os.path import dirname, join
import io, json, random, runpy, sys
from grid_convex_lift import grid_lift, analyze


def positions(W):
    # Eliminate middle u of the interior path c--u--v in K_{2,3}.
    c0,c1,v0,v1,a,b=map(F,W)
    R=a*b/(a+b); A=c0+c1+R; B=v0+v1+R; D=A*B-R*R
    c=(c1*B+R*v1)/D
    v=(A*v1+R*c1)/D
    return c,(a*c+b*v)/(a+b),v


def sample(t,a,b):
    a=F(a);b=F(b);p=b/(a+b)
    W=(F(3,2)+a*p*t,F(3,2)-a*p*t,
       F(3,2)-(3+b*(1-p))*t,F(3,2)+(3+b*(1-p))*t,a,b)
    assert all(1<=w<=2 for w in W)
    assert positions(W)==(F(1,2),F(1,2)+p*t,F(1,2)+t)
    return {"point":positions(W),"value":W}


def norm(a,b):
    return max(abs(x-y) for x,y in zip(a,b))


def value(ans):
    return list(map(F,ans["value"]))


def main():
    for k in range(1,21):
        for a,b in ((1,2),(2,1)):
            W=sample(F(1,10*k),a,b)
            c,u,v=W["point"]
            assert (u-c)/(v-c)==F(b,a+b)
    print("40 exact profiles with separated inverse fiber ratios")

    for z in (480,960,4800,48000):
        e=F(1,z);t=48*e
        x=sample(t,2,1)["point"];y=sample(t,1,2)["point"]
        assert norm(x,y)==16*e
        for p,r in ((x,F(1,3)),(y,F(2,3))):
            for k in range(8):
                c,u,v=[a+(e if k>>j&1 else -e) for j,a in enumerate(p)]
                assert abs((u-c)/(v-c)-r)<F(1,12)
    print("4 accuracy scales and all associated error-cube corners")

    r=random.Random(1829517)
    for n in range(1,7):
        S=[{"point":[F(r.randrange(-5,6),3) for _ in range(n)],
            "value":[F(r.randrange(-5,6),2) for _ in range(4)]} for _ in range(8)]
        for k in range(25):
            x=[F(r.randrange(-12,13),6) for _ in range(n)]
            y=[a+F(r.randrange(-5,6),13) for a in x]
            h=F(r.randrange(1,5),4)
            A=grid_lift(x,h,S);B=grid_lift(y,h,S)
            assert norm(value(A),value(B))<=F(A["global_lipschitz_bound"])*norm(x,y)
            for p,Y in ((x,A),(y,B)):
                C=Y["corners"]
                assert len(C)<=n+1
                assert p==[sum(F(z["coefficient"])*h*z["grid_index"][j] for z in C)
                           for j in range(n)]
    print("150 generic Lipschitz pairs with exact corner barycenters")

    points=[(u,v,w) for u in (-1,0,1) for v in (-1,0,1) for w in (-1,0,1)]
    S=[{"point":p,"value":(p[0]+2*p[1],p[1]-p[2])} for p in points]
    for v in map(F,("0","1/2","-1/2","1/3","-1/3")):
        for x in ((v,v,0),(0,v,v),(v,0,v)):
            assert value(grid_lift(x,1,S))==[x[0]+2*x[1],x[1]-x[2]]
    print("15 affine grid-face and tie controls")

    root=(F(1,2),)*3
    S=[sample(F(0),F(3,2),F(3,2))]
    S.extend(sample(F(t,120),a,b) for t in range(-12,13) if t for a,b in ((1,2),(2,1)))
    for i in range(1,21):
        p=sample(F(i,240),1,2)["point"]
        a=grid_lift(p,F(1,120),S,origin=root)
        W=value(a)
        assert all(1<=z<=2 for z in W)
        assert norm(positions(W),p)<=6*F(a["active_radius"])
    assert value(grid_lift(root,F(1,120),S,origin=root))==[F(3,2)]*6
    print("20 harmonic chart instances with exact reference anchor")

    for spec in (
        {"query":[0],"step":0,"samples":S},
        {"query":[0],"step":1,"samples":[]},
        {"query":[0.5],"step":1,"samples":[{"point":[0],"value":[0]}]},
        {"query":[0],"step":1,"samples":[{"point":[0,0],"value":[0]}]}):
        try:
            analyze(spec)
        except ValueError:
            pass
        else:
            raise AssertionError("invalid chart accepted")
    old=sys.argv[:];out=io.StringIO()
    try:
        sys.argv=["grid_convex_lift.py","--example"]
        with redirect_stdout(out):
            runpy.run_path(join(dirname(__file__),"grid_convex_lift.py"),run_name="__main__")
    finally:
        sys.argv=old
    assert value(analyze(json.loads(out.getvalue())))==[F(5,6),F(1,2)]
    print("4 invalid chart inputs and CLI passed")


if __name__=="__main__":
    main()

"""Author cold replay for A429; standard library."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from random import Random
from runpy import run_path

A=run_path(str(Path(__file__).with_name("t-tool-2026-cat0-double-barycenter-certificate.py")))
bound,lingoes,slope,sgn,axes,star,Q,audit=(A[k] for k in (
    "directional_bound","lingoes","slope_qsqrt2","qs_sign","product_stars",
    "star_anchor","quadratic","audit"))


def euclidean():
    R=Random(906)
    for i in range(120):
        m=R.randrange(4,14)
        p=R.randrange(2,m-1)
        X=[(i,R.randrange(-9,10),R.randrange(-5,6)) for i in range(m)]
        weights=[R.randrange(1,10) for _ in X]
        a,b=F(sum(weights[:p])),F(sum(weights[p:]))
        z=[F(weights[i],a) if i<p else F(-weights[i],b) for i in range(m)]
        mu=[sum(z[i]*X[i][j] for i in range(p)) for j in range(3)]
        nu=[-sum(z[i]*X[i][j] for i in range(p,m)) for j in range(3)]
        d=lambda i,j:sum((x-y)**2 for x,y in zip(i,j))
        T=[[d(i,j) for j in X] for i in X]
        L=F(4,max(map(max,T)))
        S=[[t*L for t in row] for row in T]
        result=audit(S,z,[L*d(x,mu) for x in X],[L*d(x,nu) for x in X],L*d(mu,nu))
        assert result["Q2"] == -2*L*d(mu,nu)<=0
        assert result["terms"][3]==0


def _bary(pts,weights,dim):
    br={}
    for x,w in zip(pts,weights):
        i,r=x[dim]
        br[i]=br.get(i,0)+w*r
    T=sum(br.values())
    u=max(br,key=br.get)
    a=max(F(0),2*br[u]-T)
    return u,a


def branching():
    R=Random(429906)
    have_slack=0
    def d(a,b):
        return sum((r-s if i==j else r+s)**2
                   for ((i,r),(j,s)) in zip(a,b))
    for _ in range(180):
        # All labels distinct and geometrically in a product of two finite
        # real stars with rational radial lengths, not merely formal tables.
        n=R.randrange(4,15)
        p=R.randrange(2,n-1)
        X=R.sample(list(product(product(range(4),range(1,5)),
                               product(range(3),range(1,6)))),n)
        w=[R.randrange(1,9) for _ in X]
        a,b=sum(w[:p]),sum(w[p:])
        z=[F(t,a) if i<p else F(-t,b) for i,t in enumerate(w)]
        u=tuple(_bary(X[:p],z[:p],j) for j in range(2))
        v=tuple(_bary(X[p:],[-t for t in z[p:]],j) for j in range(2))
        D=[[d(x,y) for y in X] for x in X]
        k=F(4,max(map(max,D)))
        D=[[k*t for t in row] for row in D]
        out=audit(D,z,[k*d(x,u) for x in X],[k*d(x,v) for x in X],k*d(u,v))
        assert out["Q2"] <= out["norm2"]*lingoes(n)
        if out["terms"][3]>0:
            have_slack+=1
    assert have_slack
    return have_slack


def extreme():
    n=0
    for p,q in product(range(2,14),repeat=2):
        for r in (F(1),F(1,2),F(1,100)):
            D,z,x,y=axes(p,q,1,r)
            C=audit(D,z,x,y)
            h=F(1,p)+F(1,q)
            assert C["norm2"]==h
            assert C["Q2"]==4*(1-F(1,p))+4*r*r*(1-F(1,q))-2*(1+r*r)
            if r==1 or q==2:
                assert C["terms"]==(0,0,0,0,0)
                assert C["Q2"]==bound(p,q)*h
            n+=1
    for m in range(4,81):
        assert lingoes(m)==max(bound(p,m-p) for p in range(1,m))
        D,z=star(m-1)
        assert Q(D,z)/sum(a*a for a in z)==bound(m-1,1)
        if m>=6:
            p=m//2
            q=m-p
            D,z,x,y=axes(p,q)
            assert Q(D,z)/sum(a*a for a in z)==lingoes(m)
        assert sgn(*slope(m))==(-1 if m<=6 else 1)
    assert slope(4)==(-1,0)
    assert slope(5)==(F(-4,5),0)
    # Five-point mixed slope at r=1/sqrt(3) is strictly worse than the
    # star slope; 16/5-12sqrt(3)/5 < -4/5 is 3 > (5/3)^2.
    assert F(3)>F(5,3)**2
    assert sgn(F(17,6),-2)==1
    D,z,x,y=axes(3,4)
    assert Q(D,z)==F(5,3)
    # Attempted counterfeit barycentric profiles of a four-cycle fail
    # even though its diameter and symmetric diagonal checks pass.
    D=[[min(abs(i-j),4-abs(i-j))**2 for j in range(4)] for i in range(4)]
    z=[1,-1,1,-1]
    assert Q(D,z)==8
    try:
        audit(D,z,[1]*4,[1]*4,0)
        raise AssertionError("impossible variance profiles were accepted")
    except ValueError:
        pass
    # Barycentric distances of a real product: wrong anchor profile
    # cannot simply claim its geometric realizability from a table.
    D,z,x,y=axes(4,5)
    x[0]=F(0)
    try:
        audit(D,z,x,y)
        raise AssertionError("damaged true profile was accepted")
    except ValueError:
        pass
    return n


def main():
    euclidean()
    slack=branching()
    n=extreme()
    print("120 Euclidean and 180 true random product-star witnesses;",
          slack,"positive cross-variance deficits")
    print(n,"exact radius/population product tables; 77 size/branch/derivative checks")
    print("True seven-point d violation and two invalid-profile controls passed.")


if __name__=="__main__":
    main()

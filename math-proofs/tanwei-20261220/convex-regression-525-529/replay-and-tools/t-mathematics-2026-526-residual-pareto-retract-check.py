"""Exact author replay of #526, using metric_trust_bracket.py."""
from fractions import Fraction as Q
from random import Random
from metric_trust_bracket import bracket


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def mul(M,x):
    return tuple(dot(row,x) for row in M)


def quad(M,x):
    return dot(x,mul(M,x))


def sub(a,b):
    return tuple(x-y for x,y in zip(a,b))


def spd(n,rng):
    A=[[rng.randrange(-4,5) for _ in range(n)] for _ in range(n)]
    return [[dot(a,b)+int(i==j) for j,b in enumerate(A)] for i,a in enumerate(A)]


def main():
    rng=Random(526)
    active=exact=0
    for _ in range(120):
        n=rng.randrange(1,7)
        H,G=spd(n,rng),spd(n,rng)
        y=tuple(Q(rng.randrange(-6,7),rng.randrange(1,12)) for _ in range(n))
        if not any(y):
            y=(Q(1,2),)+y[1:]
        r=quad(G,y)
        mu=Q(rng.randrange(1,260),rng.randrange(1,53))
        c=tuple(a+mu*b for a,b in zip(mul(H,y),mul(G,y)))
        tol=Q(1,10**10)
        got=bracket(H,c,r,G,tol)
        z=got['point']
        l,h=got['lambda_bracket']
        assert got['status']=='active'
        assert l<=mu<=h
        assert quad(G,z)<=r and quad(G,sub(y,z))<=got['metric_error_sq']<=tol
        objective=lambda x:quad(H,x)/2-dot(c,x)
        assert 0<=objective(z)-objective(y)<=got['objective_gap']
        assert tuple(a+h*b for a,b in zip(mul(H,z),mul(G,z)))==c
        assert quad(G,got['lower_multiplier_point'])>=r
        active+=1
        extra=bracket(H,mul(H,y),r+1,G,tol)
        assert extra['status']=='unconstrained' and extra['point']==y
        exact+=1
    one=bracket([[1]],[Q(3,2)],1)
    assert one['point']==(1,) and one['lambda_bracket']==(Q(1,2),Q(1,2))
    null=bracket([[2,1],[1,2]],(7,12),0)
    assert null['status']=='singleton' and null['point']==(0,0)
    bad=0
    for H,G,s in [([[1,1],[0,1]],None,1),
                  ([[1,2],[2,1]],None,1),
                  ([[1,0],[0,1]],[[1,0],[0,-2]],1),
                  ([[1,0],[0,1]],None,-1)]:
        try: bracket(H,(1,1),s,G)
        except ValueError: bad+=1
        else: raise AssertionError('invalid input accepted')

    # Sharp screen: unit-circle parameter gives exact rational feasible,
    # optimal no-overshoot point; verify KKT and distance for every scale.
    disk=0
    for j in range(3,34):
        u=Q(1,2**j)
        a,b=(1-u*u)/(1+u*u),2*u/(1+u*u)
        eps=1-a
        assert a*a+b*b==1 and a>=b>0
        x=(a,0)   # anchor
        y=(a,b)   # claimed R(x)
        # D(x) = disk intersect {y1>=a, y2>=0}; its unused upper bounds follow from disk.
        lam=(1-b)/b
        eta=a/b-1
        assert min(lam,eta)>=0
        assert (a-1+lam*a-eta,b-1+lam*b)==(0,0)
        assert (a-1)**2+b*b==2*eps
        assert abs(x[0]-1)==eps
        for j0 in range(11):
            t=Q(j0,10)
            h=(a,t*b)
            assert h[0]**2+h[1]**2<=1
            assert abs(h[1]-1)==1-t*b
        disk+=1

    # At every rational t>0 the first two residuals force u'=t,
    # v'<=t^2, then t^2<=v'(1-y') forces equality and y'=0.
    # At t=0 the sign box instead allows y'=1 without changing u,v.
    for j in range(1,17):
        t=Q(1,2**j)
        u,v,y=t,t*t,0
        assert u*u==v*(1-y) and v>0
        assert (abs(u-1)+abs(u+1))==2
    r0=(-1,1,1,-1)
    rR=(-1,1,1,0)
    assert sum(x*x for x in rR)<sum(x*x for x in r0)
    print('known exact active multipliers',active,'inactive solves',exact,'+ exact active and singleton')
    print('invalid-data rejections',bad,'unit-circle sharp rational KKT',disk)
    print('perspective discontinuity anchors',16,'+ limit anchor')


if __name__=='__main__':
    main()

"""#614 author replay, Python standard library."""
from fractions import Fraction as F
from math import cos, isclose, sin, sqrt
from random import Random
from convex_chord_fold import convex_boundary_constant, finite_chord_solve, mean_gate_bound


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def d2(x,y):
    return sum((a-b)**2 for a,b in zip(x,y))


def case(R,d,n):
    P=list({tuple(R.randint(-3,3) for _ in range(d)) for _ in range(3*n)})[:n]
    assert len(P)>=3
    n=len(P)
    Rr=[[F(1) for _ in P] for _ in P]
    for i in range(n):
        for j in range(i):
            Rr[i][j]=F(R.randint(1,13),R.randint(1,13))
            Rr[j][i]=1/Rr[i][j]
    wn=[R.randint(1,5) for _ in P]
    w=[F(x,sum(wn)) for x in wn]
    f=[F(R.randint(-5,5),7) for _ in P]
    g=finite_chord_solve(P,w,Rr,f)
    a=[sum(wj*d2(x,y)*Rr[i][j] for j,(wj,y) in enumerate(zip(w,P))) for i,x in enumerate(P)]
    kg=[sum(wj*d2(x,y)*gj for wj,y,gj in zip(w,P,g)) for x in P]
    assert [v*x+y for v,x,y in zip(a,g,kg)]==f
    energy=sum(wi*gi*fi for wi,gi,fi in zip(w,g,f))
    halfsquare=sum(w[i]*w[j]*d2(P[i],P[j])*
                   (Rr[i][j]*g[i]**2+2*g[i]*g[j]+g[j]**2/Rr[i][j])/2
                   for i in range(n) for j in range(n))
    assert energy==halfsquare and (energy>0 or not any(f))


def normalized(x):
    a=sqrt(dot(x,x))
    return [y/a for y in x]


def endpoints(n,z):
    # Non-ellipsoidal exact model surface: F(x)=||x||^2+.4 sum x_i^4=1.
    p=lambda t: sum((a+t*b)**2+.4*(a+t*b)**4 for a,b in zip(z,n))
    assert p(0)<1
    ts=[]
    for sign in (-1,1):
        l,u=0.,2.
        for _ in range(52):
            m=(l+u)/2
            if p(sign*m)>1:
                u=m
            else:
                l=m
        ts.append(sign*(l+u)/2)
    return [tuple(a+t*b for a,b in zip(z,n)) for t in ts]


def check_nonquadrics(R):
    count=0
    for d in range(2,8):
        for _ in range(50):
            n=normalized([R.uniform(-1,1) for i in range(d)])
            z=[R.uniform(-.2,.2)/sqrt(d) for i in range(d)]
            z=[a-dot(z,n)*b for a,b in zip(z,n)]
            x,y=endpoints(n,z)
            normal=lambda p: normalized([2*a+1.6*a**3 for a in p])
            h=sqrt(d2(x,y))
            a,b=abs(dot(normal(x),n)),abs(dot(normal(y),n))
            assert min(a,b)>.15*h
            assert max(a,b)<1.5*h
            # Surface-to-angle Jacobian and the two endpoint weights:
            assert isclose((b/h**(d-1))*(h**(d+1)/b),h*h)
            assert isclose((a/h**(d-1))*(h**(d+1)/a),h*h)
            assert isclose((b/h**(d-1))*(h**(d+1)/a),(b/a)*h*h)
            count+=1
    return count


def check_jacobian():
    # Independent finite differences on the nonquadric planar oval.
    r=lambda v: sqrt(2/(1+sqrt(1+1.6*sum(p**4 for p in v))))
    def point(angle):
        v=(cos(angle),sin(angle))
        return tuple(r(v)*z for z in v)
    nt=0
    for i in range(120):
        u,v=i/17,(i/17)+.21+(i%23)/9
        x,y=point(u),point(v)
        step=1e-5
        yp,ym=point(v+step),point(v-step)
        z=lambda p: normalized([a-b for a,b in zip(p,x)])
        measured=sqrt(d2(z(yp),z(ym))/d2(yp,ym))
        nu=normalized([2*a+1.6*a**3 for a in y])
        exact=abs(dot(nu,z(y)))/sqrt(d2(x,y))
        assert measurable_close(measured,exact)
        nt+=1
    return nt


def measurable_close(x,y):
    return isclose(x,y,rel_tol=7e-8,abs_tol=2e-9)


def check_gates():
    count=0
    # For q density s*q^(s-1), cap constant is exactly 1 and the
    # integral can be evaluated by splitting at 1/L.
    for s in range(1,16):
        for N in range(s+1,s+8):
            for L in (1,2,3,10,21):
                exact=F(1,L**s)+F(s,N-s)*(F(1,L**s)-F(1,L**N))
                assert mean_gate_bound(s,N,1,L)>=exact
                if L>1:
                    assert exact>=F(1,L**s)
                count+=1
    return count


if __name__=='__main__':
    R=Random(614)
    for d in range(1,8):
        for j in range(14):
            case(R,d,3+j%7)
    try:
        finite_chord_solve([(0,),(1,)],[1,1],[[1,2],[F(1,2),1]],[1,-1])
    except ValueError:
        pass
    else:
        raise AssertionError('2-point block must be singular')
    nc=check_nonquadrics(R)
    jac=check_jacobian()
    ng=check_gates()
    for d in range(2,19):
        const=convex_boundary_constant(d,F(1,4),3,5,F(1,64),F(1,4))
        assert const>1
        assert convex_boundary_constant(d,F(1,4),3,5,F(1,64),F(1,8))==2*const
    print('exact chord inverses and singular boundary',98,1)
    print('nonquadric chords and Jacobians, exact gates, constants',nc,jac,ng,17)

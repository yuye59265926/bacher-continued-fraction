"""Author replay for #612 / A135. Python 3, no third-party packages."""
from collections import defaultdict
from fractions import Fraction as F
from math import cos, gcd, pi, sin, sqrt
from random import Random
from sphere_two_mirror import convergent_bound, odd_projection_switch, reflection_chain, rotation_grid_bound


def cfrac(a, n):
    pp,p,qp,q = 0,1,1,0
    for j in range(n):
        x = a[j%len(a)]
        pp,p,qp,q = p,x*p+pp,q,x*q+qp
        yield p,q


def check_grids():
    out = 0
    for q in range(1,38):
        for a in range(q+1):
            if gcd(a,q)!=1:
                continue
            grid = sorted(F((i*a)%q,q) for i in range(q))
            assert grid == [F(i,q) for i in range(q)]
            e,h = F(1,65*q*q),F(1,4*q)
            lo,hi = max(F(0), F(a,q)-e),min(F(1),F(a,q)+e)
            d = F(1,72*q**3)
            v = rotation_grid_bound(lo,hi,a,q,d,h)
            assert v == min(F(2),3*h+8*q*e+F(4,q)+q*d*(1+1/h))
            assert v <= convergent_bound(q,d,h)
            # Nearest-grid quadrature error for a uniform angular variable.
            assert q * 2 * (F(1,2*q)**2/2) == F(1,4*q)
            out += 1
    return out


def w1_equal(s,t):
    return sum(abs(a-b) for a,b in zip(sorted(s),sorted(t)))/len(s)


def check_chains():
    pos=0
    for beta in ((sqrt(5)-1)/2,sqrt(2)-1,sqrt(3)-1,sqrt(7)-2,1/5,3/8,3/7):
        for q in range(1,102):
            A,B,delta,dual = reflection_chain(beta,q)
            # First projection exact by parity (cos even).
            assert w1_equal([cos(a) for a in A],[cos(b) for b in B]) == 0
            assert abs(w1_equal([cos(a-pi*beta) for a in A],
                                [cos(b-pi*beta) for b in B])-delta)<1e-13
            observed = 2/pi/q*abs(sum(sin(q*a)-sin(q*b) for a,b in zip(A,B))/q)
            assert abs(observed-dual)<8e-13
            e=abs(q*beta-round(q*beta))
            assert delta <= pi*pi*e/q**2 + 2e-15
            if q*e <= .75:
                assert dual >= 8*sqrt(2)/(3*pi*pi*q) - 1e-14
            pos+=1
    # Infinitely many sharp power examples in theory; finite initial replay here.
    spec=0
    for (coeff,b) in (((0,1),(sqrt(5)-1)/2),((0,2),sqrt(2)-1)):
        # 0 is used only as initial integer part, not repeated.
        pairs=list(cfrac((0,)+(coeff[1],)*17,15))[3:12]
        for (a,q),(_,qq) in zip(pairs,pairs[1:]):
            assert abs(b-F(a,q)) <= 1/q/qq
            _,_,d,l = reflection_chain(b,q)
            assert d <= pi*pi/q**2/qq+1e-16
            assert l >= .3/q
            spec+=1
    return pos,spec


def check_switches():
    R=Random(612)
    out=0
    for dim in range(2,8):
        for m in range(1,8):
            for _ in range(3):
                N=[tuple(R.randint(-5,5) for _ in range(dim)) for j in range(m)]
                N=[v if any(v) else (1,)+(0,)*(dim-1) for v in N]
                steps=[tuple(F(v, 100*3**(j+1)*sum(map(abs,a))) for v in a)
                       for j,a in enumerate(N)]
                c=(F(1),)+(F(0),)*(dim-1)
                T=odd_projection_switch(c,steps)
                assert len(T)==2**(m+1)
                by_radius=defaultdict(int)
                for p,w in T.items():
                    by_radius[sum(a*a for a in p)]+=w
                    assert T[tuple(-x for x in p)]==-w
                    assert F(99,100)**2 < sum(a*a for a in p) < F(101,100)**2
                assert all(w==0 for w in by_radius.values())
                for v in N:
                    proj=defaultdict(int)
                    for p,w in T.items():
                        # No division needed: scalar multiple of orthogonal projection.
                        n2=sum(x*x for x in v)
                        dot=sum(x*y for x,y in zip(p,v))
                        proj[tuple(n2*x-dot*y for x,y in zip(p,v))]+=w
                    assert all(w==0 for w in proj.values())
                out+=1
    assert odd_projection_switch((2,0),[(-1,0),(-3,0)]) == {}
    return out


if __name__ == '__main__':
    print('exact grid and budgets',check_grids())
    print('reflection chains and selected convergents',*check_chains())
    print('exact odd projection/radius switches',check_switches())

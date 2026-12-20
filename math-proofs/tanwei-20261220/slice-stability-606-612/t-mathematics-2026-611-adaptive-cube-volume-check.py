"""Author replay #611. Requires A133 radial_side.py for transport toy only."""
from fractions import Fraction as F
from itertools import combinations
from math import comb
from random import Random

from adaptive_cube_volume import (
    dot,smallball_sq_bound,half_budget_sq_bound,orthogonal_transcript,
    determinant,section_minor,
)
from radial_side import spherical_angle_pair,with_common_angles


def rotated_smallball(a):
    """Exact n=4 toy: second row chosen by sign of first answer."""
    # Left first-coordinate half: second row = e2, residual two coordinates.
    left=4*a*a
    # Right half: rotated square, second row = (3e2+4e3)/5.
    x,y=F(3,5),F(4,5)
    h=F(5,7)*a
    assert h<=1/y
    cut=x+y-2*x*y*h
    A=4*a*h-F(14,5)*h*h
    H=2*a*h*h-F(14,15)*h**3
    right=2*cut*A+4*x*y*H
    return (left+right)/16


def main():
    rg=Random(6112026)
    gram=minors=toy=small=fields=0
    for n in range(1,12):
        for k in range(1,n+3):
            raw=[tuple(F(rg.randrange(-11,12),rg.randrange(1,6)) for i in range(n))
                 for j in range(k)]
            y=tuple(F(rg.randrange(-10,11),11) for i in range(n))
            meas=tuple(dot(a,y) for a in raw)
            rows=orthogonal_transcript(raw)
            assert len(rows)<=min(n,k)
            for v,c,m in rows:
                assert dot(v,v)==m and dot(v,y)==dot(c,meas)
                assert v==tuple(sum(t*a[i] for t,a in zip(c,raw)) for i in range(n))
                assert all(dot(u,v)==(m if u==v else 0) for u,_,_ in rows)
                gram+=1
            if n<=8:
                for d in range(1,len(rows)+1):
                    B=[v for v,_,m in rows[:d]]
                    Z=determinant([[dot(x,z) for z in B] for x in B])
                    vals=[determinant([[v[j] for j in J] for v in B])**2
                          for J in combinations(range(n),d)]
                    J,sq=section_minor(B)
                    assert sq==max(vals)/Z and sum(vals)==Z
                    assert sq>=F(1,comb(n,d))
                    minors+=1
    for k in range(1,39):
        for r in (F(0),F(1,512),F(1,256),F(1,70),F(2,7)):
            u=smallball_sq_bound(2*k,k,r)
            assert half_budget_sq_bound(k,r)==min(u,(42*r)**(2*k))
            if r<=F(1,256):
                assert u<=F(1,4)**(2*k)
            small+=1
    for j in range(1,128):
        a=F(j,128)
        prob=rotated_smallball(a)
        assert 0<prob<=a*a/2 and prob*prob<=smallball_sq_bound(4,2,a/4)
        toy+=1
    for p in range(1,11):
        U0,_=spherical_angle_pair(p)
        V,W=with_common_angles(p)
        D=set(u for u,_ in U0)
        assert sum(w for u,w in V if u in D)==F(1,2) and not any(u in D for u,w in W)
        for n in range(2,15):
            c=[F(rg.randrange(-11,12),11) for _ in range(n)]
            e=[F(rg.randrange(-11,12),11) for _ in range(n)]
            lam=F(1,9)
            rates=[F(2**(2*j)) for j in range(n)]
            s=[1 if x>=y else -1 for x,y in zip(c,e)]
            def dual_expect(t):
                total=0
                for z,R,sg in zip(t,rates,s):
                    for A,q in ((V,(1+z)/2),(W,(1-z)/2)):
                        total+=q*sum(w*sg*(lam*R)**p for u,w in A if u in D)/R**p/n
                return total
            assert dual_expect(c)-dual_expect(e)==lam**p*sum(abs(x-y) for x,y in zip(c,e))/(4*n)
            fields+=1
    print(f"{gram} orthogonal answers; {minors} exact section minors; {small} volume bounds; "
          f"{toy} adaptive rotated-section toys; {fields} scale-local dual moments")


if __name__=="__main__":
    main()

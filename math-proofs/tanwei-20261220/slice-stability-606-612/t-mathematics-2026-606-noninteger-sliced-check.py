"""Rational author replay for #606. Keep next to noninteger_sliced.py."""
from fractions import Fraction as F
from random import Random
from math import comb

from noninteger_sliced import (
    dimension,filter_bounds,sqrt_upper,budget,best_budget,
    multiplier_zero_integer,
)


def polynomial(l,d):
    """Normalized Jacobi/zonal polynomial P_l^(d), exact coefficients."""
    if not l:
        return [F(1)]
    prev,now=[F(1)],[F(0),F(1)]
    for j in range(1,l):
        a=F(2*j+d-2,j+d-2)
        b=F(j,j+d-2)
        v=[F(0)]+[a*x for x in now]
        for i,x in enumerate(prev):
            v[i]-=b*x
        prev,now=now,v
    return now


def angular_beta_ratio(z,r,d):
    """m_0(z+2r)/m_0(z) from beta integral."""
    A=F(1)
    for i in range(r):
        A*=(z+1+2*i)/(z+d+2*i)
    return A


def main():
    count=zeros=0
    for d in range(2,10):
        assert sum(dimension(j,d) for j in range(22))==comb(d+20,d-1)+comb(d+19,d-1)
        for l in range(29):
            u=l%2
            P=polynomial(l,d)
            assert sum(P)==1 and all(not c for j,c in enumerate(P) if j%2!=u)
            for z in (F(1,3),F(3,2),F(23,7),F(67,3),F(0),F(2),F(5)):
                actual=sum(c*angular_beta_ratio(z+u,(j-u)//2,d)
                           for j,c in enumerate(P) if c)
                formula=F(1)
                for j in range(u,l,2):
                    formula*=(z-j)/(z+j+d)
                assert actual==formula
                if z.denominator==1:
                    assert (not actual)==multiplier_zero_integer(z,l)
                    zeros+=1
                else:
                    assert actual
                count+=1
    expo=0
    for d in range(2,18):
        a=F(37,31)
        b=F(d-1,2)
        k=d//2
        c=k-b
        for n in range(1,20):
            # Product beta(a,b)*beta(a+b,c) vs k beta(a+j,1) factors.
            left=F(1)
            for j in range(n):
                left*=(a+j)/(a+b+j)*(a+b+j)/(a+b+c+j)
            right=F(1)
            for j in range(k):
                right*=(a+j)/(a+j+n)
            assert left==right
            expo+=1
    rg=Random(6062026)
    roots=0
    for i in range(173):
        x=F(rg.randrange(0,10000),rg.randrange(1,1000))
        n=i%13
        e=F(1,10**n)
        r=sqrt_upper(x,n)
        assert r*r>=x and (r<e or (r-e)**2<=x)
        roots+=1
    certs=0
    for p in [F(3,2),F(1001,1000),F(1999,1000),F(43,7)]:
        for d in (2,3,6):
            L=800*d
            h=F(1,50)
            inv=filter_bounds(p,d,L,h)
            A=sum(dimension(j,d)*a for j,a in enumerate(inv))
            eps=1/(10**6*A*(p+1))
            got=budget(p,d,eps,L,h,places=20)
            assert got[1]<F(1,6)
            assert got[2]<budget(p,d,1,1)[2]
            assert got[2]>=budget(p,d,0,L,h,places=20)[2]
            assert best_budget(p,d,eps,[0,16,80,500,1000])[-1]<=budget(
                p,d,eps,0)[-1]
            certs+=1
    print(f"{count} Jacobi/Beta harmonic multipliers ({zeros} integer cases); "
          f"{expo} beta-to-exponential factorizations; "
          f"{roots} directed rational square roots; {certs} noninteger budgets")


if __name__=="__main__":
    main()

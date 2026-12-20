"""Author replay for #608. Requires A129 noninteger_sliced.py."""
from fractions import Fraction as F
from math import comb
from random import Random
from plane_sliced import (
    beta_integer_moments,plane_filters,plane_budget,best_plane_budget,
)
from noninteger_sliced import dimension,sqrt_upper


def rising(x,j):
    r=F(1)
    for i in range(j):
        r*=x+i
    return r


def sphere_moment(d,i,j):
    return rising(F(1,2),i)*rising(F(1,2),j)/rising(F(d,2),i+j)


def fejer(n,t):
    T=[F(1),t]
    while len(T)<n:
        T.append(2*t*T[-1]-T[-2])
    return (n+2*sum((n-k)*T[k] for k in range(1,n)))/n**2


def main():
    mom=0
    for d in range(2,17):
        J=beta_integer_moments(d,40)
        for j,x in enumerate(J):
            assert x==sum(comb(j,i)*sphere_moment(d,i,j-i) for i in range(j+1))
            mom+=1
    beta=0
    for d in range(3,17):
        b=F(d-2,2)
        k=(d-1)//2
        for l in range(19):
            a=F(7+l,2)
            # Base beta and the fractional supplement multiply to
            # the integer-order beta; log law equals k negative exponentials.
            for r in (1,2,7,11):
                left=rising(a,r)/rising(a+b,r)*rising(a+b,r)/rising(a+k,r)
                right=F(1)
                for j in range(k):
                    right*=(a+j)/(a+j+r)
                assert left==right
                beta+=1
    kernel=0
    rg=Random(6082026)
    for n in range(2,27):
        assert fejer(n,F(1))==1
        for _ in range(32):
            t=F(rg.randrange(-197,198),197)
            assert 0<=fejer(n,t)<=1
            kernel+=1
    inv=budgets=0
    for d in (3,4,5,8,9,14):
        for p in (F(1),F(3,2),F(2),F(8),F(103,17)):
            L=550*d
            h=F(1,80)
            X=plane_filters(p,d,L,h)
            assert all(x>0 for x in X)
            A=sum(dimension(l,d)*(p+1+l)*V for l,V in enumerate(X))
            eps=1/(10**4*A)
            t,B,C=plane_budget(p,d,eps,L,h)
            assert B<F(1,6) and t==h
            assert C<=plane_budget(p,d,1,L,h)[2]
            assert best_plane_budget(p,d,eps,[0,25,L//4,L])[-1]<=plane_budget(p,d,eps,0)[2]
            budgets+=1
            for j in range(5):
                u=F(j+1,13)
                assert sqrt_upper(u)**2>=u
                inv+=1
    # d=2 -> the projection is exactly the whole space, and the tool
    # uses a safe rational upper on its p-th power.
    assert plane_budget(2,2,F(1,9),15)[2]==F(1,81)
    print(f"{mom} spherical second-plane moments; {beta} beta/exponential factorizations; "
          f"{kernel} angular Fejer kernel checks; {budgets} all-order budgets; "
          f"{inv} rational root controls; 1 full-plane check")


if __name__=="__main__":
    main()

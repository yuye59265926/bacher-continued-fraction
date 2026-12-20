"""Author replay for #618/A141."""
from fractions import Fraction as F
from itertools import product
from math import comb, factorial
from random import Random
from finite_view_rank import rank_budget,degree_for_half,rational_projection_kernel,posterior_ball_bound


def ev(Q,t):
    z=F(0)
    for a,w in Q.items():
        for b,x in zip(a,t):
            w*=x**b
        z+=w
    return z


def check_degrees():
    n=0
    for d in range(2,13):
        for k in range(1,d):
            for m in (1,2,3,7,10,35,200,2500):
                l=degree_for_half(d,k,m)
                a,b,h=rank_budget(d,k,l,m)
                assert h>=F(a,2)
                if l>1:
                    a,b,h=rank_budget(d,k,l-1,m)
                    assert h<F(a,2)
                n+=1
    return n


def check_poly():
    R=Random(618)
    counter=0
    for d,k,m in ((2,1,2),(2,1,3),(3,1,3),(3,2,2),(4,2,2),(4,3,2)):
        for _ in range(12):
            planes=[]
            for _ in range(m):
                base=[[int(i==j) if i<k else R.randint(-4,5)
                       for j in range(k)] for i in range(d)]
                planes.append(base)
            Q=rational_projection_kernel(planes,m+1)
            assert Q and all(sum(a)>0 for a in Q)
            for base in planes:
                for _ in range(12):
                    z=[F(R.randint(-9,12),R.randrange(1,9)) for _ in range(k)]
                    assert not ev(Q,[sum(x*y for x,y in zip(row,z)) for row in base])
            counter+=1
    return counter


def check_hermite():
    n=0
    A,B={0:1},{1:2}
    for j in range(51):
        C=A if j==0 else B
        expct={j-2*i:(-1)**i*factorial(j)*2**(j-2*i)//(factorial(i)*factorial(j-2*i))
               for i in range(j//2+1)}
        assert C==expct
        if j:
            U={a+1:2*c for a,c in B.items()}
            for a,c in A.items():
                U[a]=U.get(a,0)-2*j*c
            A,B=B,U
        for b,val in C.items():
            if j:
                # Coarse exponential bound for the squared normalized
                # coefficient after pulling out j^{-b}.
                assert F(val*val*j**b,2**j*factorial(j))<=2**(10*j)
            n+=1
    return n


def check_probability():
    n=0
    for D in (4,7,12,42,80,1024):
        for h in range((D+1)//2,D+1,max(1,D//20)):
            for rho in (F(1,30),F(1,24),F(1,11),F(1,3),F(3,2)):
                a=posterior_ball_bound(D,h,rho)
                assert 0<a<=1
                if 3*D*rho*rho<h:
                    assert a*a>=(3*D*rho*rho/h)**h
                assert posterior_ball_bound(D,h,rho/3)<=a
                n+=1
    return n


if __name__=='__main__':
    print('dimension budgets and exact rational multipliers',check_degrees(),check_poly())
    print('Hermite coefficients and Gaussian budgets',check_hermite(),check_probability())

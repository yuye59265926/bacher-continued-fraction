"""Author replay for #617 / A140; Python standard library."""
from collections import Counter
from fractions import Fraction as F
from math import cos, factorial, sin
from random import Random
from limited_angle_budget import (
    interpolation_factor,fourier_budget,dyadic_design,pencil_grid)


def peval(c,x):
    z=F(0)
    for a in reversed(c):
        z=z*x+a
    return z


def check_poly():
    R=Random(617); num=0
    for n in range(1,17):
        for _ in range(61):
            lo=F(R.randrange(1,17),13)
            hi=lo+F(R.randrange(0,55),9)
            coeff=[F(R.randint(-12,30),7) for _ in range(n+1)]
            x=F(R.randrange(-49,50),50)*hi
            ts=[-lo+2*lo*F(i,n) for i in range(n+1)]
            data=[peval(coeff,t) for t in ts]
            recover=F(0)
            leb=F(0)
            for i,t in enumerate(ts):
                b=F(1)
                for j,u in enumerate(ts):
                    if i!=j:
                        b*=(x-u)/(t-u)
                recover+=b*data[i]
                leb+=abs(b)
            assert recover==peval(coeff,x)
            C=interpolation_factor(n,lo,hi)
            assert leb<=C and abs(recover)<=C*max(map(abs,data))
            num+=1
    return num


def check_grid():
    n=0
    for s in range(1,5):
        tau=F(1,7*s)
        rho=min(F(1,16),tau/8)
        for j in range(5):
            T=list(pencil_grid(s,j,tau))
            assert len(T)==(j+1)**s
            assert len(set(T))==len(T)
            assert all(max(map(abs,t))<=tau for t in T)
            n+=len(T)
        assert rho<=tau/8
    return n


def check_budget():
    ncases=0
    for s in range(0,5):
        for a in range(2,13):
            rho=F(1,a)
            G=3*(1+2/rho)*6**s
            for bits in (12,42,85,230,570):
                n,R,num=dyadic_design(bits,rho,s)
                delta=F(1,2**bits)
                assert (num==(n+1)**s if s else num is None)
                cap=fourier_budget(R,n,rho,delta,pencil_codimension=s)
                rem=2*R**(n+1)/factorial(n+1)
                assert rem<=2*(3*R/(n+1))**(n+1)
                assert G**n*rem<=2*F(1,4**(n+1))/G
                assert G**n*G**n<=2**bits
                assert cap==min(2,G**n*(R*delta+rem)+rem)
                ncases+=1
    return ncases


def check_convolutions():
    # 1D toy: normalized uniform increments with independent convolution.
    # Check exact single-step variance and total support from the scaled
    # discrete three-point law; evaluate separate continuous sinc model.
    n=0
    for m in range(1,28):
        M=Counter({0:1})
        for _ in range(m):
            out=Counter()
            for p,k in M.items():
                out[p-1]+=k; out[p]+=2*k; out[p+1]+=k
            M=out
        assert min(M)==-m and max(M)==m and sum(M.values())==4**m
        assert sum(p*p*k for p,k in M.items())*F(1,m*m*4**m)==F(1,2*m)
        for x in (.3,.7,1.,2.,3.4,4.):
            z=sum(k*cos(x*p/m) for p,k in M.items())/4**m
            assert abs(z-(.5+.5*cos(x/m))**m)<2e-14
            u=sin(x)/x
            # Independent midpoint integration of one uniform factor.
            q=sum(cos(x*(-1+(2*j+1)/4096)) for j in range(4096))/4096
            assert abs(q**m-u**m)<3e-7 and abs(u)<1
            n+=1
    return n


if __name__=='__main__':
    print('exact polynomial identities and grids',check_poly(),check_grid())
    print('cutoff budgets and convolution comparisons',check_budget(),check_convolutions())

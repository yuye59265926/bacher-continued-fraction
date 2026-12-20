"""Author replay for #609. Requires A129 noninteger_sliced.py."""
from fractions import Fraction as F
from decimal import Decimal,localcontext
from math import comb,factorial

from log_window_sliced import (
    exp_neg_upper,beta_window_norm,log_profile_bounds,integer_band_filters,
    upper_band_budget,
)
from noninteger_sliced import dimension,multiplier_zero_integer


def dec(x):
    x=F(x)
    return Decimal(x.numerator)/Decimal(x.denominator)


def density_poly(p,L):
    co=[F(0)]*(2*p+1)
    for i in range(p+1):
        for j in range(p+1):
            co[i+j]+=(-1)**j * comb(p,i)*comb(p,j)*(1+L)**(p-j)
    return co


def poly_eval(co,x):
    y=Decimal(0)
    for c in reversed(co):
        y=y*x+c
    return y


def exp_resolvent_poly(co,p):
    # G solves pG-G'=f' on the interior.
    result=[F(0)]*(len(co)-1)
    for i in range(1,len(co)):
        for k in range(1,i+1):
            result[i-k]+=co[i]*F(factorial(i),factorial(i-k)*p**k)
    return result


def main():
    norm=interior=crossover=0
    with localcontext() as ctx:
        ctx.prec=75
        for p in range(1,10):
            a=p+1
            G=sum(F(comb(p,j)*factorial(j),p**(j+1)) for j in range(p+1))
            C0=p*G+F(a,a+p)
            for L in [F(2),F(7,3),F(6),F(18),F(100)]:
                co=density_poly(p,L)
                Z=beta_window_norm(p,L)
                assert Z==sum(c*L**(i+1)/(i+1) for i,c in enumerate(co))
                W=log_profile_bounds(p,L)
                assert W.normalizer==Z+2*(1+L)**p/a
                assert W.positive_mass_upper<=1
                assert 0<W.tail_energy<F(1,2)
                assert W.projection_upper_power==2**p*3**(p-1)*(W.action_upper+2*W.tail_energy)
                # Coarse uniform scalar action constant times L^-p.
                C=2*4**(2*p)*(3*C0)**p
                a0=2*4**(2*p)*F(3,2)**p
                C+=a0*((a+2*C0)**p+F(a,a+p)**p/a)
                assert W.action_upper*L**p<=C
                norm+=1
                gg=list(map(dec,exp_resolvent_poly(co,p)))
                Ld=dec(L)
                end=-dec(F(a,a+p)*(1+L)**p)
                atL=poly_eval(gg,Ld)
                for j in range(13):
                    s=Ld*j/12
                    D=poly_eval(gg,s)+(-p*(Ld-s)).exp()*(end-atL)
                    f=((1+s)*(1+Ld-s))**p
                    upper=dec(C0)*f*(1/(1+s)+1/(1+Ld-s))
                    assert abs(D)<=upper
                    interior+=1
                at0=gg[0]+(-p*Ld).exp()*(end-atL)
                for j in range(1,9):
                    s=-Decimal(j)/2
                    D=(p*s).exp()*(a*dec((1+L)**p)*(1-s.exp())+at0)
                    assert abs(D)<=dec((a+2*C0)*(1+L)**p)*(p*s).exp()
                    crossover+=1
    bands=0
    budgets=0
    for d in range(2,9):
        for p in range(1,12):
            L=2*p+19
            h=F(1,17)
            A=integer_band_filters(p,d,L,h)
            assert all(v>0 and f==multiplier_zero_integer(p,l) for l,(f,v) in enumerate(A))
            c=F(d//2+2)/h
            assert A[p+2][1]==A[p][1]*(2*p+d+c)
            bands+=len(A)
            a=upper_band_budget(p,d,F(1,10)**1000,F(20),F(32),35,h)
            b=upper_band_budget(p,d,0,F(20),F(32),35,h)
            assert b[-1]<=a[-1]
            budgets+=1
    exp_checks=0
    with localcontext() as ctx:
        ctx.prec=60
        for j in range(1,77):
            x=F(j,11)
            q=exp_neg_upper(x)
            assert 0<q<=1 and dec(q)>=(-dec(x)).exp()
            exp_checks+=1
    print(f"{norm} log profile normalizers; {interior} polynomial resolvents + "
          f"{crossover} left tail controls; {bands} integer mode flags/radii; "
          f"{budgets} cutoff budgets; {exp_checks} exponential enclosures")


if __name__=="__main__":
    main()

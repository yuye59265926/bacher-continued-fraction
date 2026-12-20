"""Author replay for #607 porosity/crossover. Needs A128 and A129."""
from decimal import Decimal, localcontext
from fractions import Fraction as F
from itertools import product

from log_ray_tomography import angular_pair,dot,ray_distance_inf,pack,mix_rays
from noninteger_sliced import filter_bounds,dimension
from detuned_sliced import (
    augmented_angles,detuned_filters,detuned_budget,lower_plan,rational_radial,
)


def dec(x):
    x=F(x)
    return Decimal(x.numerator)/Decimal(x.denominator)


def power_moments(A,row,p):
    a=Decimal(0)
    b=Decimal(0)
    p=dec(p)
    for x,w in A:
        s=dec(dot(row,x))
        if s>0:
            a+=dec(w)*s**p
        elif s<0:
            b+=dec(w)*(-s)**p
    return a,b


def main():
    filters=0
    for k in range(1,10):
        for d in range(2,7):
            for e in (F(1,4),F(1,51),F(1,10**8),-F(1,5),-F(1,10**8)):
                p=k+e
                if p<1:
                    continue
                h=F(1,19)
                G=detuned_filters(k,p,d,2*k+25,h)
                A=filter_bounds(p,d,2*k+25,h)
                for l,(g,a) in enumerate(zip(G,A)):
                    sing=l>=k+2 and (l-k)%2==0
                    err=abs(e)*a if sing else a
                    assert g>=err
                    if l==k+2:
                        assert g==G[k]*(abs(e)+2*k+d)
                    filters+=1
                G0=detuned_filters(k,k,d,2*k+25,h)
                if abs(e)<F(1,10**6):
                    assert max(abs(x/y-1) for x,y in zip(G,G0))<F(1,10**5)
    geometric=moments=0
    with localcontext() as ctx:
        ctx.prec=45
        for k in range(1,8):
            V,W=augmented_angles(k)
            A,B=angular_pair(k)
            assert all(dot((1,0),tuple(sum(w*x[i] for x,w in T) for i in range(2)))==0
                       for T in (V,W))
            for P,Q in ((A,W),(B,V)):
                for x,_ in P:
                    for y,_ in Q:
                        assert ray_distance_inf(x,y)>=F(1,k+2)
                        geometric+=1
            for eta in [F(1,4),F(1,11),F(1,1003),-F(1,7)]:
                p=k+eta
                if p<1:
                    continue
                floor=F(1,8*5**(k+1))
                for j,s,t in product(range(1,8),(-1,1),(-1,1)):
                    row=(F(s*j,8),F(t*(8-j),8))
                    a=power_moments(V,row,p);b=power_moments(W,row,p)
                    assert min(a+b)>=dec(floor)
                    assert max(a+b)<=Decimal('0.5')
                    assert all(abs(x-y)<2*dec(abs(eta)) for x,y in zip(a,b))
                    delta=max(abs((2*x)**(1/dec(p))-(2*y)**(1/dec(p)))
                              for x,y in zip(a,b))
                    assert delta<=2*dec(abs(eta)/floor)
                    moments+=1
    plans=radii=0
    for k in range(1,7):
        for e in (F(1,4),F(1,9),F(1,100),-F(1,7)):
            p=k+e
            if p<1:
                continue
            plan=lower_plan(k,p)
            assert plan.levels==plan.n**2 and plan.spatial_lower==F(1,4*(k+2))
            assert (2+2/plan.proxy_mass_floor)*abs(e)<=plan.sliced_upper
            assert F(4**k*(4+2*(k+1)),plan.n)<=abs(e)**(k+1)
            assert plan.q==plan.q_base**p.denominator and plan.q_to_p==plan.q_base**p.numerator
            plans+=1
            R=rational_radial(p,4,6)
            V,W=augmented_angles(k)
            for T in [V,W]:
                assert sum(w*sum(x[i]**2 for i in (0,1)) for x,w in T)<=2
                assert len(mix_rays(T,R))==6*len(T)+1
                assert sum(w*x[i] for x,w in T for i in [1])==0
            for i,(z,w) in enumerate(R[1:],1):
                base=1+F(1,4*p.denominator)
                assert z==base**(i*p.denominator)
                assert w*base**(i*p.numerator)==F(1,6)
                radii+=1
    budgets=0
    for k in (1,2,5):
        for d in (2,3,6):
            L=400*d
            h=F(1,60)
            C=sum(dimension(j,d)*g for j,g in enumerate(detuned_filters(k,k,d,L,h)))
            rho=1/(10**5*C)
            end=detuned_budget(k,k,d,rho,L,h)
            p=F(k)+F(1,10**8)
            v=detuned_budget(k,p,d,rho,L,h)
            assert end[1]<F(1,5) and v[1]<F(1,5)
            assert abs(end[1]-v[1])<F(1,10**6)
            budgets+=1
    print(f"{filters} rational regularized filter checks; {geometric} ray separations; "
          f"{moments} high-precision positive/negative mass checks; "
          f"{plans} symbolic plans + {radii} small ray levels; {budgets} uniform cutoff checks")


if __name__=="__main__":
    main()

"""Author replay: exact rank/spectral checks; numerical kernel quadrature."""
from fractions import Fraction as F
from math import comb, cos, exp, factorial, log, pi, sin, sqrt
from random import Random
from sphere_projection_fold import (
    haar_upper,harmonic_dimension,iid_probe_count,invariant_rank,
    inverse_correction_multiplier,mirror_multiplier)


def compositions(l,k):
    if k==1:
        yield (l,)
    else:
        for i in range(l+1):
            for p in compositions(l-i,k-1):
                yield (i,)+p


def lap_y(poly):
    out={}
    for e,c in poly.items():
        for i,a in enumerate(e):
            if a>=2:
                f=e[:i]+(a-2,)+e[i+1:]
                out[f]=out.get(f,0)+c*a*(a-1)
    return out


def check_ranks():
    cases=0
    for d in range(2,13):
        for k in range(1,d):
            for l in range(13):
                a,n,r=invariant_rank(d,k,l)
                assert r==F(a,n) and n==harmonic_dimension(d,l) and 0<r<=1
                if k==d-1 and l>0:
                    assert r>=F(1,2)
                if k<=5:
                    assert a==len(list(compositions(l,k)))
                cases+=1
    # Exact harmonic extension of low-degree arbitrary y-monomials.
    extensions=0
    for d in range(2,8):
        for k in range(1,min(4,d)):
            s=d-k
            for l in range(9):
                for p in compositions(l,k):
                    P={p:F(1)}
                    for j in range(l//2+1):
                        lap=lap_y(P)
                        Q={a:-x/(2*(j+1)*(s+2*j)) for a,x in lap.items()}
                        assert all(lap[a]+2*(j+1)*(s+2*j)*Q[a]==0 for a in lap)
                        P=Q
                    assert not P
                    extensions+=1
    return cases,extensions


def rising(x,j):
    p=F(1)
    for i in range(j):
        p*=x+i
    return p


def check_spectrum():
    exact=0
    for d in range(5,45):
        a,c=F(d-4,2),F(d-3,2)
        b=a+1
        for l in range(55):
            beta_ratio=2**l*rising(c+1,l)/rising(2*c-a+2,l)
            jacobi_at_one=rising(c+1,l)/factorial(l)
            m=rising(a,l)*beta_ratio/(2**l*factorial(l)*jacobi_at_one)
            assert m==mirror_multiplier(d,l)
            v=inverse_correction_multiplier(d,l)
            assert (1-v)*(1+m)==1
            assert v==(b**3-b)/((l+2*b)*(l*l+b*l+b*b-1))
            exact+=1
    # Integrate the oscillatory second-factor kernel in b-scaled time.
    numeric=0
    for d in (5,6,7,10,17,41,99):
        b=(d-2)/2
        w=sqrt(3/4-1/b**2)
        for l in (0,1,3,7,18):
            h=1/1600
            y=sum(exp(-(l/b+.5)*(i+.5)*h)*sin(w*(i+.5)*h)*h/w
                  for i in range(76800))
            expected=1/((l/b+.5)**2+w*w)
            assert abs(y-expected)<1e-7, (d,l,y,expected)
            numeric+=1
    return exact,numeric


def check_counts():
    r=Random(613)
    for i in range(280):
        d=r.randint(2,25)
        e,v=F(r.randint(0,25),2000),F(r.randint(0,50),1000)
        p=F(r.randint(1,200),201)
        assert haar_upper(d,e,v)==min(F(2),24*d*(e+2*v))
        N=iid_probe_count(d,p)
        j=N//(192*d)
        assert F(1,2**j)<=p and F(1,2**(j-1))>p
        assert N>=192*d*log(1/float(p))
    return 280


if __name__=='__main__':
    print('rank-formula and exact harmonic extensions',*check_ranks())
    print('exact multipliers and quadratures',*check_spectrum())
    print('normal-law and iid bounds',check_counts())

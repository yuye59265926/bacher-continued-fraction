"""Cold author replay for #788/A311. Python standard library only.

Put beside t-tool-2026-radial-carrier-visibility.py. The Decimal boundary
integral below is independent of the rational Bessel/binomial certificate.
"""
from pathlib import Path
from decimal import Decimal as D, getcontext
from functools import lru_cache
import runpy

if "phase_blind_bound" not in globals():
    globals().update({k:v for k,v in runpy.run_path(str(Path(__file__).with_name(
        "t-tool-2026-radial-carrier-visibility.py"))).items()
        if not k.startswith("__")})

getcontext().prec=62
P=D("3.141592653589793238462643383279502884197169399375105820974944592307816406")
CUT=D("1e-65")


def sc(y):
    x=y%(2*P)
    if x>P:
        x-=2*P
    if x < -P:
        x+=2*P
    si,s=x,x
    co,c=D(1),D(1)
    z=-x*x
    i=0
    while max(abs(s),abs(c))>CUT:
        i+=1
        s*=z/(2*i*(2*i+1))
        c*=z/(2*i*(2*i-1))
        si+=s;co+=c
    return si,co


def dec(x):
    x=F(x)
    return D(x.numerator)/D(x.denominator)


@lru_cache(maxsize=12)
def geometry(n,t,phase,Q):
    out=[]
    for j in range(Q):
        alpha=2*P*j/Q
        sa,ca=sc(alpha)
        s,c=sc(n*alpha+phase)
        out.append((sa,ca,1+t*c,-n*t*s))
    return tuple(out)


def actual(n,t,r,phase,angles,Q=384):
    """Independent Decimal boundary integral over the radial parametrization."""
    G=geometry(n,t,phase,Q)
    out=[]
    for theta in angles:
        S,C=sc(theta)
        yr=yi=D(0)
        for sa,ca,h,hp in G:
            c,d=C*ca+S*sa,S*ca-C*sa
            sn,cn=sc(r*h*c)
            b=h*c-hp*d
            yr+=b*sn;yi+=b*cn
        out.append((yr*yr+yi*yi)/(r*Q)**2)
    return tuple(out)


def run():
    # Strictly positive actual coefficient plus a certified full-ball tiny
    # upper discrepancy. These are inequalities on rational intervals.
    exact=0
    for n in (3,5,7,11,15,21,31):
        for r in (F(1,3),F(2,3),F(1)):
            for t in (F(1,16*n*n),F(1,32*n*n)):
                a,b=intensity_even_mode(n,t,r,K=26)
                x=(t*(r/2)**n/factorial(n)/2)**2
                assert F(3,5)*x<a<=b<F(7,5)*x, (n,t,r,a/x,b/x)
                assert phase_blind_bound(n,t,r)>=4*b
                u,v=fourier_radius_mode(n,t,r,1,K=26)
                assert 0<u<=v
                assert (v-u)/u < F(1,10**25)
                exact+=1
    controls=0
    for r in (F(1,2),F(1)):
        for power in (2,3,5):
            for noise in (F(1,10**8),F(1,10**24),F(1,10**50)):
                n,t,b=hidden_mode(r,noise,power=power)
                assert b<=2*noise and t<=F(1,16*n*n)
                for earlier in range(3,n,2):
                    assert phase_blind_bound(earlier,F(1,16*earlier**power),r)>2*noise
                controls+=1
    pairs=[]
    for n,r in ((7,F(1)),(11,F(2,3)),(13,F(1))):
        t=F(1,16*n*n)
        x=[P*j/(n*13) for j in range(13)]
        f=actual(n,dec(t),dec(r),D(0),x)
        g=actual(n,dec(t),dec(r),P/2,x)
        direct=max(abs(a-b) for a,b in zip(f,g))
        lo,hi=intensity_even_mode(n,t,r,K=27)
        ref=dec((hi+lo)/2)
        coef=sum(a*sc(2*n*theta)[1] for a,theta in zip(f,x))/len(x)
        assert abs(coef/ref-1)<D("1e-14"), (n,coef,ref)
        assert D("3.99")<direct/ref<D("4.01")
        assert direct<=dec(phase_blind_bound(n,t,r))
        pairs.append((n,float(direct)))
    print(f"PASS #788/A311: {exact} exact radial interval fixtures, {controls} "
          "precision cutoff certificates, and 3 independent Decimal true "
          "quadrature-phase body pairs.")
    print("n, actual fixed-radius discrepancy:",pairs)

if __name__=="__main__":
    run()

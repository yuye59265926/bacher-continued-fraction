"""Cold author replay: rational bounds plus independent angular identities."""
from fractions import Fraction as F
from math import factorial,pi,sin,log
from pathlib import Path
import random
import runpy

if "certificate" not in globals():
    api=runpy.run_path(str(Path(__file__).with_name(
        "t-tool-2026-dark-ring-jet-stability-cutoff.py")))
    for k in ("power2","sqrt_up","j1_bracket","dark_bracket","grid_sizes",
              "certificate","choose_cutoffs","invisible_band","uniform_grid_invisible"):
        globals()[k]=api[k]


def bessel_range(n,x,y):
    # Independent exact interval Taylor propagation on a radius enclosure.
    minsum=F(0);maxsum=F(0)
    for k in range(32):
        d=factorial(k)*factorial(n+k)
        lo=(x/2)**(n+2*k)/d
        hi=(y/2)**(n+2*k)/d
        if k%2:
            minsum-=hi;maxsum-=lo
        else:
            minsum+=lo;maxsum+=hi
    rem=(y/2)**(n+64)/(factorial(32)*factorial(n+32))
    return minsum-rem,maxsum+rem


def main():
    rng=random.Random(785)
    for k in range(250):
        q=F(rng.randint(1,10**8),rng.randint(1,10**8))*power2(rng.randrange(-2048,2049))
        b=sqrt_up(q)
        assert q<=b*b<=q*(1+F(1,2**59))**2
    assert sqrt_up(F(1,1024))==F(1,32)
    assert dark_bracket()==(F(19,5),F(39,10))
    x,y=F("3.8317059702075"),F("3.8317059702076")
    assert j1_bracket(x)[0]>0>j1_bracket(y)[1]
    for n in range(3,81):
        lo,hi=bessel_range(n,x,y)
        assert F(1,25)*F(19,10)**n/factorial(n)<lo<=hi<=F(2**n,factorial(n))
    for m in range(1,101):
        out=invisible_band(m);coeff=uniform_grid_invisible(m)
        assert out["real_unknowns"]>m and max(coeff)<=out["degree"]
        assert all(n>=3 and n%2 for n in coeff)
        assert max(abs(sum(c*sin(pi*n*j/m) for n,c in coeff.items()))
                   for j in range(m))<2e-13
    # Actual bad-input examples: f=cos(n theta)/(1+n^2), H^2 norm <=1.
    # D1 is zero, D2 RMS <= the certified pure-mode upper below.
    for n in (5,11,21,41,81,161):
        a=F(1,1+n*n)
        delta=(a*F(2**n,factorial(n)))**2
        row=choose_cutoffs(1,2,0,delta,100)
        assert row["upper"]**2>=a*a/2
        assert row["light_grid"]==grid_sizes(row["smoothed_cutoff"])[0]
    # Practical cold budget tables: exact upper and alias slack.
    b0=F(2);last=None
    for k in (80,120,240,480,720,1200):
        d=F(1,10**k)
        r=choose_cutoffs(1,2,d,d,180,True)
        t=certificate(r["old_cutoff"],r["smoothed_cutoff"],1,2,d,d,False)
        assert r["upper"]>=t["upper"]
        assert r["upper"]<=b0
        b0=r["upper"];last=r
    assert last["upper"]<F(1,1000)
    S=choose_cutoffs(1,F(3,2),F(1,10**120),F(1,10**120),30,True,grid_budget=(80,161))
    assert S["light_grid"]<=80 and S["dark_grid"]<=161
    print("PASS: 250 rational sqrt tests, certified dark-root bracket and "
          "78 Bessel orders, 100 explicit invisible uniform grids, six "
          "pure-mode lower controls, rational regularization/alias budgets.")

if __name__=="__main__":
    main()

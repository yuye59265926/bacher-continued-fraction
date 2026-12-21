"""Cold replay #843; same-dir A366 and A365, stdlib only."""
from pathlib import Path
from runpy import run_path
from math import pi,log,isclose,gcd
get=lambda f:run_path(str(Path(__file__).with_name(f)))
A=get("t-tool-2026-macroscopic-torus-edge-window.py")
B=get("t-tool-2026-jump-torus-arithmetic.py")
row=A["row_resistance"]; th=A["opening_threshold"]; profile=A["profile"]; win=A["window"]
c=2/pi
for m,n in ((2,9),(3,10),(3,11),(5,11),(5,12),(5,13),(5,14),(7,33)):
    s,t=B["sums"](n,m,0)
    assert isclose(th(n,m),s/t,rel_tol=4e-14)
    k=pow(m,-1,n)
    assert isclose(row(n,k),row(n,n-k),rel_tol=2e-14)
for m,a in ((5,1),(5,2),(5,3),(5,4),(2,1),(7,3),(7,4)):
    q,C,D=profile(m,a)
    C1,D1=profile(m,-a)[1:]
    assert isclose(C,C1,abs_tol=2e-13) and isclose(D,-D1,abs_tol=2e-13)
    n=20000*m+a
    L=c*log(n)+C
    assert abs(n*(th(n,m)-L)-D)<.0002
    n1=2500*m+a;n2=20000*m+a
    # remove the explicit log/N^2: the scaled remainder must stay bounded
    z=[n*n*(th(n,m)-(c*log(n)+C+D/n))-c*log(n) for n in (n1,n2)]
    assert abs(z[1]-z[0])<.02
for a in (1,4):
    n=425+a
    q,C,D=profile(5,a)
    L=c*log(n)+C
    x,d,status=B["fit"](n,5,L)
    if a==1:
        assert x==0 and status=="weak open"
    else:
        w=win(5,a)
        assert x>0 and abs((x/d)*n**3-w["power3_coeff"])<.23
for m,a,n in ((2,1,401),(5,2,402)):
    q,C,D=profile(m,a)
    L=c*log(n)+C+D/n
    x,d,status=B["fit"](n,m,L)
    u=win(m,a)
    got=(x/d)*n**4/log(n)
    assert x>0 and abs(got/u["log_power4_coeff"]-1)<.44
    assert B["fit"](n,m,L+1.5*log(n)/n**2)[0]==0
print("PASS: 8 full-Fourier one-row controls; 7 signed first-order windows;",
      "opposite coprime residues and centered log/N^4 weak-edge controls")

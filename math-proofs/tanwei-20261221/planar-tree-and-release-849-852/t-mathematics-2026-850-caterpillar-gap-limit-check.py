"""Cold replay for #850/A373. Independent rational checks, stdlib only."""
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path
from math import pi
A=run_path(str(Path(__file__).with_name("t-tool-2026-caterpillar-gap-limit.py")))
gap,witness,lim=A["gaps"],A["witness"],A["limit"]
assert gap(400,[100])[1]==F(3,2) and gap(400,[200])[1]==1
assert abs(lim(400,[200])/lim(400,[100])-2.25)<1e-14
for k in range(1,41):
    n=200*k;J=[100+200*i for i in range(k)]
    assert gap(n,J)[1]==F(1,k)
    assert abs(lim(n,J)/(k*k)-3*pi*pi/4)<1e-12
count=0
for n,J,fraction in [
    (1200,[300],.75), (1200,[600],.75),
    (6000,[1000,3000,5000],.75),
    (6000,[300+600*j for j in range(10)],.55),
    (20000,[10000],.9)]:
    v=witness(n,J,2*fraction*lim(n,J))
    Q,E,s=v["points"],v["edges"],v["expansion"]
    assert all(v["released"][k]==n+2+i for k,i in enumerate(J))
    assert Q[n]==(-s,s/2) and Q[n+1]==(n*s,F(n%2,2)*s)
    for i in range(n):
        if i not in J:
            assert Q[n+2+i]==(i*s,s*(F(i%2,2)+(1 if i%2 else -1)))
    def energy(e):
        x,y=(a-b for a,b in zip(Q[e[0]],Q[e[1]]))
        return F(3,4)*x*x+y*y
    assert max(map(energy,E))==v["max_squared"]<1
    assert abs(float(n*n*(s-1))-fraction*lim(n,J))<1e-9
    count+=1
print("PASS:",count,"entire exact rational finite witnesses; optimal centered layouts for k=1..40")

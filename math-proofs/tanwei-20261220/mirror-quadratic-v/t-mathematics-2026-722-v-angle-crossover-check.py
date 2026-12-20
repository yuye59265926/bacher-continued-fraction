"""Author replay: #722 / A245, standard library only."""
import sys,random
from pathlib import Path
from fractions import Fraction as Q
if "v_angle_crossover" not in sys.modules:
    from importlib import util
    p=Path(__file__).with_name("t-tool-2026-v-angle-crossover.py")
    spec=util.spec_from_file_location("v_angle_crossover",p)
    m=util.module_from_spec(spec);sys.modules[spec.name]=m;spec.loader.exec_module(m)
from v_angle_crossover import limiting_bracket,finite_bracket
U=[(0,0),(1,1)]; H=[(0,0),(Q(1,2),Q(3,4)),(1,1)]; A=[(1,1)]
def unit(g):
    if g<=1:return g-g*g/3
    return 1-1/(3*g)
def uniform(k,t):
    if t<=(1-k)/(3-k):return 4*t*t/(1-t)-8*t**3/(3*(1-k)*(1-t)**2)
    return 2*(1-k)*t-(1-k)**2*(1-t)/3
count=0
for n in (6,12,24):
    old=None
    for g in (Q(0),Q(1,7),Q(1,2),Q(1),Q(2),Q(11,3),Q(25)):
        r=limiting_bracket(U,A,g,n)
        assert r["lo"]<=unit(g)<=r["hi"]
        if old is not None: assert old <= unit(g)
        old=unit(g);count+=1
for t in (Q(1,200),Q(1,10),Q(1,4),Q(3,4)):
    for k in (Q(1,20),Q(1,2),Q(11,12),Q(97,100)):
        r=finite_bracket(U,A,k,t,16)
        assert r["lo"]<=uniform(k,t)<=r["hi"] and r["scaled_taylor_error"]==0
        count+=1
# Four exact polynomials for the genuine interior active pool.
def integ(a,b,f,c):
    a,b=Q(a),Q(b)
    def q(u):return c(u)**2/f-2*u*c(u)
    return (b-a)*(q(a)+4*q((a+b)/2)+q(b))/6
v=1+integ(0,Q(1,4),Q(3,2),lambda u:3*u/2)
v+=integ(Q(1,4),Q(1,2),Q(3,2),lambda u:Q(3,8))
v+=integ(Q(1,2),Q(3,4),Q(1,2),lambda u:Q(3,8))
v+=integ(Q(3,4),1,Q(1,2),lambda u:u/2)
assert v==Q(77,96) and v-Q(19,24)==Q(1,96)
err=None
for n in (8,16,32,64):
    r=limiting_bracket(H,A,1,n)
    assert r["lo"]<=v<=r["hi"] and r["profile"][n//2]==Q(3,8)
    if err is not None: assert r["variance"]==err/4
    err=r["variance"];count+=1
# Independent prior analytic finite value for a nonmonotone contaminated example.
p=[(Q(2,3),Q(39,1024)),(1,Q(985,1024))]
r=finite_bracket(H,p,Q(1,2),Q(1,5),32)
assert r["lo"]<=Q(689021,4718592)<=r["hi"]
count+=1
# Make sure gamma=1 coalescence gives the anticipated certified increasingly
# tight bracket in this discontinuous-density example.
for h in (Q(1,32),Q(1,64),Q(1,128),Q(1,512)):
    t=h/(2+h)
    r=finite_bracket(H,A,1-h,t,32)
    assert r["gamma"]==1
    assert r["lo"]/(1-t)/h**2<=v<=r["hi"]/(1-t)/h**2
    assert r["scaled_taylor_error"]<=Q(32,9)*h
    count+=1
for k,t in ((0,Q(1,2)),(1,Q(1,2)),(Q(1,2),0)):
    try:finite_bracket(U,A,k,t)
    except ValueError:count+=1
    else:raise AssertionError("unsupported data accepted")
print("OK:",count,"exact crossover, old finite truths, active pool and rejection checks")
print("Nonmonotone crossover coefficient:",v,"unconstrained:",Q(19,24))

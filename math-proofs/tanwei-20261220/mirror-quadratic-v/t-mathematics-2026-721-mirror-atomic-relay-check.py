"""TV #721 / A244 author replay, stdlib only."""
from pathlib import Path
from fractions import Fraction as Q
import sys,random
if "mirror_atomic_relay" not in sys.modules:
    from importlib import util
    p=Path(__file__).with_name("t-tool-2026-mirror-atomic-relay.py")
    spec=util.spec_from_file_location("mirror_atomic_relay",p)
    m=util.module_from_spec(spec);sys.modules[spec.name]=m;spec.loader.exec_module(m)
from mirror_atomic_relay import RadialCDF,solve_mirror
R=[(0,0),(Q(1,2),Q(3,4)),(1,1)]
k=Q(1,2);lam=Q(2,5);w=Q(39,2048);b=Q(2,3);a=Q(7,16);c=Q(21,64)
h=Q(1,2);A=[(b,lam*w),(1,lam*(h-w))]
count=0
# Exact nonlocal example: independently integrate four polynomial pieces.
def S(x,y,f):
    x,y=Q(x),Q(y)
    return (y-x)*(f(x)+4*f((x+y)/2)+f(y))/6
X=lambda p:p*p/3
Y=lambda p:p*p-p+Q(3,8)
r0=lambda u:3*u/2
r1=lambda u:(1+u)/2
def jj(u,Rr,C,E,B):
    return X(Rr(u)+E-C(u))-B(Rr(u))+k*u*(C(u)-E)
J=S(0,a,lambda u:jj(u,r0,lambda u:3*u/4,0,X))
J+=S(a,Q(1,2),lambda u:jj(u,r0,lambda u:c,0,X))
J+=S(Q(1,2),b,lambda u:jj(u,r1,lambda u:c,0,Y))
J+=S(b,1,lambda u:jj(u,r1,lambda u:c,w,Y))
value=2*lam*((1-k)*(w*b*b+h-w)+2*J)
assert value==Q(689021,4718592)
assert 3*a*a-6*a+2+8*w*(1-b)==0
assert 2-3*a-b>0 and 2-3*a-1+4*w<0 and c-w>Q(1,4)
assert a>0 and (1-a)*(1-a)<Q(1,3)
assert sum(wt for rr,wt in A)==Q(1,5)
for n in (8,24,48,96):
    res=solve_mirror(R,k,A,n)
    assert not res["exact"] and res["lo"]<=value<=res["hi"]
    assert abs(res["profile"][-1]-c)<=1/Q(n)
    assert b in res["edges"]
    count+=1
# Exact output, independent known endpoint formula. For interior a and
# uniform base, simply restrict to [0,a] and renormalize active mass.
def uniform_endpoint(k,tt,L):
    if tt<=(1-k)/(3-k):
        return L*L*(4*tt**2/(1-tt)-8*tt**3/(3*(1-k)*(1-tt)**2))
    return L*L*(2*(1-k)*tt-(1-k)**2*(1-tt)/3)
for a0 in (Q(0),Q(1,5),Q(2,3),Q(1)):
    for k0 in (Q(1,5),Q(1,2),Q(4,5)):
        for t0 in (Q(1,20),Q(1,4),Q(3,4)):
            active=a0*(1-t0)+t0
            x=active*uniform_endpoint(k0,t0/active,a0)
            res=solve_mirror([(0,0),(1,1)],k0,[(a0,t0)],11)
            assert res["exact"] and res["lo"]==res["hi"]==x
            count+=1
# Weighted discrete KKT and order change in five varied radial histograms.
rng=random.Random(721)
for j in range(20):
    d=[rng.randint(1,10) for _ in range(5)]
    knots=[(Q(i,5),Q(sum(d[:i]),sum(d))) for i in range(6)]
    k=Q(rng.randint(1,8),9);t=Q(rng.randint(1,6),7); l=(1-t)/2
    A=[(Q(3,7),t/2),(Q(5,7),t/2)]
    v=solve_mirror(knots,k,A,8+j)
    K=RadialCDF(knots); f=Q(0); C=v["profile"]; H=t/l; z=v["midpoints"]
    assert tuple(sorted(C))==C and 0<=C[0]<=C[-1]<=H
    for i,(x,c) in enumerate(zip(z,C)):
        e=sum((w/l for a,w in A if a<=x),Q(0))
        f+=(v["edges"][i+1]-v["edges"][i])*(k*x-K.inv(K.value(x)+e-c))
        assert f<=0
        if (C[i]<C[i+1] if i+1<len(C) else C[i]<H): assert f==0
    count+=1
for bad in ([(1,1)],[(-1,Q(1,4))],[(1,0)],[(1,Q(1,2)),(1,Q(1,2))]):
    try: solve_mirror([(0,0),(1,1)],Q(1,2),bad)
    except ValueError: count+=1
    else: raise AssertionError("invalid data accepted")
# Four-site asymmetric boundary: all simple relay paths, exact rewards.
from itertools import permutations
V=[(0,Q(1)),(1,Q(3,4)),(0,Q(1,2)),(1,Q(1,4))]
def e(i,j):
    a,x=V[i];b,y=V[j]
    return (x-y)**2+(a!=b)*2*(1-Q(99,100))*x*y
paths=[]
for length in range(3):
    for mids in permutations((1,2),length):
        p=(0,)+mids+(3,)
        paths.append((sum(e(i,j) for i,j in zip(p,p[1:])),p))
assert sorted(paths)[0]==(Q(17,80),(0,1,2,3))
assert sorted(paths)[1][0]==Q(63,200)
count+=1
print("OK:",count,"exact/enclosed cost, nonlocal, weighted KKT and rejection checks")
print("nonlocal exact:",value,float(value))

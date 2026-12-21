"""#775 replay: exact positive-time reads and independent rational Taylor check."""
from fractions import Fraction as F
import importlib.util
from math import factorial
from itertools import product
from pathlib import Path
import random
import sys


def load():
    if "a298" in sys.modules:
        return sys.modules["a298"]
    path=Path(__file__).with_name("t-tool-2026-positive-time-robust-matching.py")
    spec=importlib.util.spec_from_file_location("a298",path)
    mod=importlib.util.module_from_spec(spec)
    sys.modules[spec.name]=mod
    spec.loader.exec_module(mod)
    return mod


a=load()


def taylor_shifted(W,beta,t):
    """Independent matrix Taylor via L - beta(NI-11.T); only at t beta N=1."""
    N=1+max(j for i,j in W)
    assert t*beta*N==1
    delta={uv:w-beta for uv,w in W.items()}
    M=[F(0)]*N
    for (i,j),w in delta.items():
        M[i]+=abs(w);M[j]+=abs(w)
    T=2*t*max(M) # bound on infinity operator norm times t
    assert T<1
    v=[F(1)]+[F(0)]*(N-1)
    S=F(1)
    for k in range(1,24):
        y=[F(0)]*N
        for (i,j),w in delta.items():
            d=(-t*w/k)*(v[i]-v[j])
            y[i]+=d;y[j]-=d
        v=y
        S+=v[0]
    tail=T**24/factorial(24)/(1-T/25)
    ev=[sum((F(-1)**j/factorial(j) for j in range(k+1)),F(0)) for k in (23,24)]
    z=[(u-F(1,N))*v for u in (S-tail,S+tail) for v in ev]
    return F(1,N)+min(z),F(1,N)+max(z)


def center(I):
    return sum(I)/2


rng=random.Random(775)
beta=128
cases=((2,((0,1,-1),)),(6,((0,3,-1),(1,4,1),(2,5,-1))))
num=0
for s,H in cases:
    commands=[(1,)*s,(2,)*s,(0,)*s]+[tuple(rng.randrange(1,3) for _ in range(s)) for j in range(10)]
    for d in commands:
        p=a.protocol(d,beta)
        inc={1+2*i:x for i,x in enumerate(d)}
        W=a.heated(a.graph(s,H,beta),inc)
        I=a.return_interval(W,p.time,p.budget/64)
        J=taylor_shifted(W,beta,p.time)
        assert max(I[0],J[0])<=min(I[1],J[1])
        # Computed measurement center remains inside the true absolute error budget
        # for all possible exact returns in the independently checked enclosure.
        error=p.budget-(I[1]-I[0])/2
        want=sum(sign*d[i]*d[j] for i,j,sign in H)
        for sign in (1,-1):
            noisy=center(I)+sign*error
            Y=a.read(p,(noisy,noisy))
            assert Y.value==want
        num+=1

# End-to-end: finite positive-time observations, then decode a signed
# perfect matching with two deliberately corrupted whole experiments.
H=cases[1][1]
rng2=random.Random(774)
rows=[tuple(rng2.randrange(1,3) for _ in range(6)) for _ in range(48)]
received=[]
for j,d in enumerate(rows):
    p=a.protocol(d,beta)
    W=a.heated(a.graph(6,H,beta),{1+2*i:x for i,x in enumerate(d)})
    I=a.return_interval(W,p.time,p.budget/64)
    measured=center(I)+(-1)**j*(p.budget-(I[1]-I[0])/2)
    result=a.read(p,(measured,measured))
    assert result.value is not None
    received.append(result.value)
received[0]=1000
received[7]=-1000

def pairings(v):
    if not v:
        yield ()
        return
    for j in v[1:]:
        for tail in pairings(tuple(x for x in v[1:] if x!=j)):
            yield ((v[0],j),)+tail

cand=[]
for P in pairings(tuple(range(6))):
    for signs in product((-1,1),repeat=3):
        model=tuple((i,j,e) for (i,j),e in zip(P,signs))
        distance=sum(obs!=sum(e*d[i]*d[j] for i,j,e in model)
                     for obs,d in zip(received,rows))
        cand.append((distance,model))
best=min(x[0] for x in cand)
assert best==2 and [M for k,M in cand if k==best]==[tuple(sorted(H))]

# All-time bound is proved, not a grid claim. Compare several exact observations
# with its numerical ceiling for signed flip under both plus/minus controls.
s=6
N=2*s+1
A=((0,3,-1),(1,4,1),(2,5,-1))
B=((0,3,1),(1,4,1),(2,5,-1))
both={v:F(v%3) for v in range(1,N)}
Wa,Wb=[a.heated(a.graph(s,H,beta),both) for H in (A,B)]
bound=a.separation_upper(s,beta)
for t in (F(1,beta*N),F(3,beta*N-2),F(5,beta*N-2)):
    I,J=[a.return_interval(w,t,bound/1000) for w in (Wa,Wb)]
    assert max(abs(I[0]-J[1]),abs(I[1]-J[0]))<bound

p=a.protocol((1,2,1,2,1,2))
assert p.time==F(1,1664) and p.budget==F(1,64*1664**3)
print(f"PASS #775/A298: {num} physical single-time commands, both error signs; "
      f"N=13 tolerance {float(p.budget):.4g}; 48-row decode with 2 corruptions; flip bound checked at 3 times.")

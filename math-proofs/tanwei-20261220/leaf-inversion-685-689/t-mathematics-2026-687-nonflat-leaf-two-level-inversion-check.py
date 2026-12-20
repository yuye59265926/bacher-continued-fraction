"""Author replay #687, stdlib; companion A210 in same directory."""
from fractions import Fraction as F
from pathlib import Path
from itertools import permutations,product
from random import Random
import importlib.util
import sys
if "_a210" not in sys.modules:
    s=importlib.util.spec_from_file_location("_a210",Path(__file__).with_name(
        "t-tool-2026-nonflat-leaf-two-level-inversion.py"))
    m=importlib.util.module_from_spec(s)
    s.loader.exec_module(m)
    sys.modules["_a210"]=m
A=sys.modules["_a210"]

# Independent true arc maximization in w=v² coordinates, with endpoints.
def arc_support(x,r):
    V=[F(0),F(1,4)]
    if x<0 and 0<-r/(2*x)<F(1,4):
        V.append(-r/(2*x))
    parts=[(F(0),F(0)),(x,F(1))]+[(x*v*v+r*(F(1,4)+v),v*v) for v in V]
    return max(parts)  # at any tie choose the true right slope.

rng=Random(687)
ct=0
for _ in range(96):
    x=F(rng.randrange(-19,16),rng.randrange(1,6))
    r=F(rng.randrange(1,12),rng.randrange(1,5))
    q,b=A.curved_roof(x,r)
    assert (q,b)==arc_support(x,r)
    if x<=-2*r:
        assert A.tail_inverse(q,r)==(x,b)
    ct+=1

# Direct curvature difference for sums of actual clipping thresholds.
def D(x,r,t,V):
    q,b=arc_support(x,r)
    if q<t:
        return F(0)
    return b * sum(w for s,w in V if s<=q)
Ncheck=0
for _ in range(48):
    r=F(rng.randrange(1,15),7)
    x1,x2=sorted(F(rng.randrange(-10,-2),2)*r for i in range(2))
    if x1==x2:
        x1-=r
    t=r/8
    V=[(F(rng.randrange(1,25),12),F(rng.randrange(1,8),9)) for j in range(7)]
    N=lambda q:sum(w for s,w in V if s<=q)
    assert (D(x2,r,t,V)-D(x1,r,t,V))/6==A.two_level_kernel(x1,x2,r,N)
    Ncheck+=1

# Three pole functions are independent; explicitly see inequality in the
# exact 3x3 evaluation matrix, plus the constructed two-pole equality.
rs=(F(1),F(11,10),F(6,5))
qs=(F(349,1000),F(350,1000),F(351,1000))
P=[[(q-r/4)**-2 for q in qs] for r in rs]
def determinant(M):
    n=len(M)
    ans=F(0)
    for s in permutations(range(n)):
        t=(-1)**sum(s[i]>s[j] for i in range(n) for j in range(i+1,n))
        for i in range(n):
            t*=M[i][s[i]]
        ans+=t
    return ans
assert determinant(P)
N=lambda q:A.gauge_models(q)[0]
M=lambda q:A.gauge_models(q)[1]
assert N(qs[0])*M(qs[-1])!=M(qs[0])*N(qs[-1])
for r,c in ((rs[0],F(1)),(rs[-1],F(5,6))):
    for p,q in zip(qs,qs[1:]):
        x,y=A.tail_inverse(p,r)[0],A.tail_inverse(q,r)[0]
        assert A.two_level_kernel(x,y,r,N)==c*A.two_level_kernel(x,y,r,M)

# Sparse bands: shifted real atoms are invisible to the complete negative
# branch, even at the pointwise trace slope, including all threshold ties.
R=[F(1,4**n) for n in range(1,9)]
V=[(3*r/16,F(1,2**n)) for n,r in enumerate(R,1)]
W=[(7*r/32,F(1,2**n)) for n,r in enumerate(R,1)]
assert V!=W
for r,k,t in product(R,(-20,-5,-2,-1),[F(0),*R]):
    assert D(k*r,r,t,V)==D(k*r,r,t,W)

# Full apparent boxes using raw threshold atom lists: remove true left
# tails by comparing right derivatives; compare upper rectangular differences.
V=[(F(k,9),F(k+1,17)) for k in range(1,10)]
W=[(F(k,11),F(k+2,19)) for k in range(1,12)]
N1=lambda s:sum(w for t,w in V if t<=s)
N2=lambda s:sum(w for t,w in W if t<=s)
for r in (F(1,6),F(1,4),F(1,3)):
    for x0 in (-4*r,-r):
        def direct(u):
            val=F(0)
            for (s,a),(t,b) in product(V,W):
                raw=F(int(max(s,t)<=u),6)
                leak=D(x0,r,t,[(s,F(1))])/6 if t<=u else F(0)
                val+=a*b*(raw-leak)
            return val
        u,v=r*3,r*2
        assert direct(u)==A.box_kernel(x0,u,r,N1,N2)
        assert direct(v)==A.box_kernel(x0,v,r,N1,N2)
        assert direct(u)-direct(v)==(N1(u)*N2(u)-N1(v)*N2(v))/6

print(f"#687: {ct} exact true arc contacts, {Ncheck} genuine double levels,")
print("two-fibre gauge, three-pole independence, sparse blind bands and boxes pass")

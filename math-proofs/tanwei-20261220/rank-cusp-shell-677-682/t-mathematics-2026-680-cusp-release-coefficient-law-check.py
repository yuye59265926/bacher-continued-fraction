"""Author replay #680, independent slope-volume extrusion and Hall enumeration."""
from fractions import Fraction as F
from itertools import combinations,product,permutations
from math import isclose,sqrt,pi
from pathlib import Path
from random import Random
import importlib.util
import sys
if "_a203" not in sys.modules:
    s=importlib.util.spec_from_file_location("_a203",Path(__file__).with_name(
        "t-tool-2026-cusp-release-coefficient-law.py"))
    m=importlib.util.module_from_spec(s)
    s.loader.exec_module(m)
    sys.modules["_a203"]=m
A=sys.modules["_a203"]


def det(v):
    d=len(v)
    return sum((-1)**sum(s[i]>s[j] for i in range(d) for j in range(i+1,d))*
               prod(v[i][s[i]] for i in range(d)) for s in permutations(range(d)))


def prod(v):
    o=1
    for x in v:
        o*=x
    return o

rng=Random(680)
ct=zeros=0
for d in (2,3,4):
    for case in range(12):
        def pool():
            return [tuple(rng.randint(-2,2) for _ in range(d)) for _ in range(rng.randrange(4))]
        U=[pool() for i in range(d)]
        V=[pool() for i in range(d)]
        actual=set(A.release_masks(U,V))
        for k in range(d+1):
            for S in combinations(range(d),k):
                pools=[V[i] if i in S else U[i] for i in range(d)]
                expected=any(det(v) for v in product(*pools))
                assert (S in actual)==expected
                cert=A.hall_witness(pools)
                if cert is not None:
                    indices,rank=cert
                    assert rank<len(indices)
                    zeros+=1
                ct+=1

# Intrinsically just extrude a ball by signed segments, one at a time.
# Projection areas come from transverse 1D lengths (Cavalieri recursion),
# not the release coefficients computed by the tool.
def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def cross(a,b):
    return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])

def norm(a):
    return sqrt(dot(a,a))

def volume(V,r):
    vol=4*pi*r**3/3
    for i,v in enumerate(V):
        nv=norm(v)
        if not nv:
            continue
        u=[x/nv for x in v]
        W=[tuple(p-q*dot(h,u) for p,q in zip(h,u)) for h in V[:i]]
        area=pi*r*r
        for j,w in enumerate(W):
            nw=norm(w)
            if nw>1e-13:
                wn=tuple(x/nw for x in w)
                width=2*r+sum(2*abs(dot(u,cross(wn,t))) for t in W[:j])
                area+=2*nw*width
        vol+=2*nv*area
    return vol

def geom(V,a,r):
    ans=0.
    for k in range(4):
        for T in combinations(range(3),k):
            ans+=(-1)**(3-k)*volume([v for i in T for v in V[i]],r*sum(a[i] for i in T))/6
    return ans

def asreal(t):
    return float(t[0])+pi*float(t[1])

sets=[
    [[(1,0,0),(0,0,1)],[(1,0,0),(0,0,1)],[(0,1,0),(0,0,1)]],
    [[(1,0,0),(0,0,1)],[(0,F(1,3),0),(0,0,1)],[(1,F(4,3),0),(0,0,1)]]]
first=[]
for V in sets:
    P=A.isotropic_zonotope_profile_3(V)
    first.append([P[(i,)][0] for i in range(3)])
    assert P[()]==(F(8,3),0)
    for r in (0.,.125,.5,1.,2.):
        assert isclose(geom(V,(1,1,1),r), 8/3+32/3*r+4*pi*r*r+4*pi*r**3/3,
                       rel_tol=1e-10,abs_tol=1e-10)
        for a in ((1,1,1),(1,0,0),(0,1,0),(0,0,1),(2,3,5),(0,0,0)):
            expected=sum(asreal(t)*r**len(S)*prod(a[i] for i in S) for S,t in P.items())
            assert isclose(geom(V,a,r),expected,rel_tol=1e-9,abs_tol=1e-9)
assert first==[[4,4,F(8,3)],[F(28,9),F(16,3),F(20,9)]]

# True positive-vertex counterexample: only order 2 in the quadratic
# model, but |x|^p on the true y=0 slice adds 2p R^(p-1).
P=A.segment_profile_2((1,0),(0,1),((0,0),(0,1)),((1,0),(0,0)))
assert P[()]==(2,0) and P[(0,)]==P[(1,)]==(0,0) and P[(0,1)]==(0,F(1,2))
for R in (.1,.5,1.,2.):
    # Direct quadrature of |x|^p Hess on the two-sided real y=0 ridge.
    p=2.5
    N=4096
    value=0.
    for i in range(N):
        u=(i+0.5)/N
        x=R*u*u
        value+=2*p*(p-1)*x**(p-2)*2*R*u/N
    assert isclose(value,5*R**1.5,rel_tol=1e-7)

# A one-color tensor does not determine the double coefficient.
for rho in (F(1,2),F(-1,2)):
    P=A.segment_profile_2((1,0),(0,1),((1,F(1,2)),(F(1,2),1)),((1,rho),(rho,1)))
    assert P[(0,)]==P[(1,)]==(2,0)
    assert P[(0,1)]==(0,1-rho/2)
# Whole Borel-law counterexample for two round support bodies.
for X in (((F(1,2),0),(0,F(-1,2))),((0,F(1,2)),(F(1,2),0))):
    U=[[int(i==j)+X[i][j] for j in range(2)] for i in range(2)]
    V=[[int(i==j)-X[i][j] for j in range(2)] for i in range(2)]
    assert (det(U)+det(V))==F(3,2)
    assert (det([[U[i][j]+V[i][j] for j in range(2)] for i in range(2)])
            -det(U)-det(V))/2==F(5,4)
    for u in ((1,0),(0,1),(F(3,5),F(4,5))):
        assert sum(u[i]*(U[i][j]+V[i][j])*u[j] for i in range(2) for j in range(2))==2

print(f"#680: {ct} exact Hall vs independent-color checks ({zeros} zero),")
print("60 true slope-parallel-body comparisons, 2D angular-color controls and nonquadratic exponent passed")

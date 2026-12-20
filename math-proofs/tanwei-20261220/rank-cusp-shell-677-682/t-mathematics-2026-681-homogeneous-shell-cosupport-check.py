"""Author replay #681, stdlib; place next to A204 original filename."""
from fractions import Fraction as F
from itertools import combinations,permutations,product
from math import factorial,isclose
from pathlib import Path
from random import Random
import importlib.util
import sys
if "_a204" not in sys.modules:
    s=importlib.util.spec_from_file_location("_a204",Path(__file__).with_name(
        "t-tool-2026-homogeneous-shell-cosupport.py"))
    m=importlib.util.module_from_spec(s)
    s.loader.exec_module(m)
    sys.modules["_a204"]=m
A=sys.modules["_a204"]

def prod(xs):
    out=1
    for x in xs:
        out*=x
    return out

def det(a):
    d=len(a)
    return sum((-1)**sum(s[i]>s[j] for i in range(d) for j in range(i+1,d))*
               prod(a[i][s[i]] for i in range(d)) for s in permutations(range(d)))

rng=Random(681)
ct=0
for d in (2,3,4):
    for _ in range(8):
        get=lambda:[tuple(rng.randrange(-2,3) for j in range(d)) for i in range(rng.randrange(4))]
        O=[get() for _ in range(d)]
        P=[get() for _ in range(d)]
        p=[F(rng.randrange(4,10),3) for _ in range(d)]
        enabled=tuple(i for i in range(d) if rng.randrange(5))
        expected={}
        for k in range(len(enabled)+1):
            for S in combinations(enabled,k):
                if any(det(w) for w in product(*(P[i] if i in S else O[i] for i in range(d)))):
                    expected.setdefault(sum((p[i]-1 for i in S),F(0)),[]).append(S)
        actual=A.weighted_release_profile(O,P,p,enabled)
        assert {e:set(ms) for e,ms in actual.items()}=={e:set(ms) for e,ms in expected.items()}
        ct+=1

# Exact independent polarization of actual slope sublevel at max t.
# No cap threshold need equal any other threshold.
n2=0
for d in (2,3,4,5):
    for j in range(16):
        t=[F(rng.randrange(0,12),rng.randrange(1,5)) for _ in range(d)]
        if j%4==0:
            t=[F(i,3) for i in range(d)]
        b=max(t)
        true_atom=F(0)
        for k in range(1,d+1):
            for I in combinations(range(d),k):
                m=sum(t[i]<b for i in I)
                slope_vol=F(k**d-m**d,factorial(d))
                true_atom+=(-1)**(d-k)*slope_vol/factorial(d)
        assert A.simplex_shell_atom(t)==(b,true_atom)
        # Lower nodes: at least one strict inactive color, so differences
        # that include it must cancel irrespective of the actual shapes.
        for a in set(t)-{b}:
            test=F(0)
            for k in range(1,d+1):
                for I in combinations(range(d),k):
                    n=sum(t[i]<=a for i in I)
                    m=sum(t[i]<a for i in I)
                    test+=(-1)**(d-k)*F(n**d-m**d,factorial(d)**2)
            assert test==0
        n2+=1

# Independently polarize the actual triangle slope annulus at nonzero
# physical t. Noninteger degrees deliberately included.
for p,q in ((3,4),(F(3,2),F(8,3)),(F(8,5),F(7,4)),(F(16,9),F(5,4))):
    c,k=A.simplex_power_profile(2,(p,q))
    for a,b in ((0,.5),(.25,.6),(.61,1.14),(1,2)):
        def volume(T,g,h):
            return .5*(g*float(p)*T**float(p-1)+h*float(q)*T**float(q-1))**2
        val=sum(sign*(volume(b,g,h)-volume(a,g,h))/2
                for g,h,sign in ((1,1,1),(1,0,-1),(0,1,-1)))
        assert isclose(val,float(c)*(b**float(k)-a**float(k)),rel_tol=1e-12)

# Actual quadrant double-release density: H2=36 x^2 y.
# Integrate inner y exactly, then use independent Simpson in x.
for R in (.3,.7,1.5,2.0):
    N=64
    vals=[18*(R*j/N)**2*(R**2-(R*j/N)**2) for j in range(N+1)]
    numerical=R/(3*N)*sum((1 if i in (0,N) else (4 if i%2 else 2))*v
                           for i,v in enumerate(vals))
    assert isclose(numerical,F(12,5)*R**5,rel_tol=2e-7)
print(f"#681: {ct} exact weighted profiles, {n2} exact joint shell atoms and")
print("lower-level zero controls, 16 true slope annuli and 4 cone quadratures pass")

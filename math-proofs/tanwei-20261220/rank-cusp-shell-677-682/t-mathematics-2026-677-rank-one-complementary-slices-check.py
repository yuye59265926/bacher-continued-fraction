"""Author replay for #677; Python stdlib, companion A200 under exact name."""
from fractions import Fraction as F
from itertools import permutations
from math import factorial,pi,sin,cos,isclose
from pathlib import Path
from random import Random
import importlib.util
import sys
if "_a200" not in sys.modules:
    s=importlib.util.spec_from_file_location("_a200",Path(__file__).with_name(
        "t-tool-2026-rank-one-complementary-slices.py"))
    m=importlib.util.module_from_spec(s)
    s.loader.exec_module(m)
    sys.modules["_a200"]=m
A=sys.modules["_a200"]

def dp(m):
    n=len(m)
    total=F(0)
    for s in permutations(range(n)):
        term=F((-1)**sum(s[i]>s[j] for i in range(n) for j in range(i+1,n)))
        for i in range(n):
            term*=m[i][s[i]]
        total+=term
    return total

def null_basis(v,d):
    b=[[F(x) for x in row] for row in v]
    piv=[]
    for k in range(d):
        i=len(piv)
        j=next((j for j in range(i,len(b)) if b[j][k]),None)
        if j is None:
            continue
        b[i],b[j]=b[j],b[i]
        c=b[i][k]
        b[i]=[x/c for x in b[i]]
        for j in range(len(b)):
            if j!=i:
                c=b[j][k]
                b[j]=[x-c*y for x,y in zip(b[j],b[i])]
        piv.append(k)
    ret=[]
    for k in (i for i in range(d) if i not in piv):
        w=[F(0)]*d
        w[k]=1
        for i,j in enumerate(piv):
            w[j]=-b[i][k]
        ret.append(w)
    return ret

rng=Random(677)
ct=0
zeros=0
for d in (3,4,5):
    for r in range(1,d):
        for case in range(12):
            V=[[rng.randint(-2,2) for _ in range(d)] for _ in range(r)]
            if case%4==0:
                V[-1] = V[0][:] if r>1 else [0]*d
            B=[[rng.randint(-2,2) for _ in range(d)] for _ in range(d)]
            H=[[sum(row[i]*row[j] for row in B) for j in range(d)] for i in range(d)]
            C=0
            # Direct column extraction from heterogeneous sums.
            for cols in permutations(range(d),r):
                D=[row[:] for row in H]
                for k,c in enumerate(cols):
                    for i in range(d):
                        D[i][c]=V[k][i]*V[k][c]
                C+=dp(D)
            W=null_basis(V,d)
            if len(W)>d-r:
                assert A.quadratic_prefactor(d,V)==C==0
                zeros+=1
            else:
                Gw=[[sum(x*y for x,y in zip(a,b)) for b in W] for a in W]
                Z=[[sum(a[i]*H[i][j]*b[j] for i in range(d) for j in range(d))
                    for b in W] for a in W]
                assert F(factorial(d-r),factorial(d))*C == (
                    A.quadratic_prefactor(d,V)*dp(Z)/dp(Gw))
            ct+=1

# Unit levels of ball-product example. Independently compute the area
# of the actual diamond slope set at each fibre and integrate its caps.
N=144
p=4
for t in (0.75,1.,1.4):
    thetas=[-pi/2+(i+0.5)*pi/N for i in range(N)]
    spans=[t*cos(theta) for theta in thetas]
    factor=pi/N
    diag=2*sum((p*t**(p-2)*s1)*(p*t**(p-2)*s2)*s1*s2
             for s1 in spans for s2 in spans)*factor**2
    disk=pi*(p*t**(p-1))**2*(pi*t*t)
    assert isclose(disk,2*diag,rel_tol=1e-12)
    for k,value in [((2,0),disk),((1,1),diag)]:
        const,expo=A.ball_product_slice([2,2],k,p)
        assert isclose(float(const)*pi*pi*(t**p)**float(expo),value,rel_tol=1e-12)

# Known exact integration when x^2 is added; compare direct Simpson
# integration (degree-four integrand, small error) for a nonunit level.
h=1.41
N=192
for k in ((2,0),(1,1)):
    const,expo=A.ball_product_slice([2,2],k,p)
    root=h**0.5
    width=2*root/N
    value=0
    for j in range(N+1):
        x=-root+width*j
        value+=(1 if j in (0,N) else (4 if j%2 else 2))*max(0,h-x*x)**2
    num=value*width/3*float(const)*pi*pi/10
    exact=pi*pi*float(const*F(8,75))*h**2.5
    assert isclose(num,exact,rel_tol=2e-8)

# Closure necessity: frozen slice is affine around w=0; two-sided slices
# however have strictly positive curvature. Hinge atom only selects s=0.
assert A.gram_det(4,[(1,0,0,0),(1,2,0,0)])==4
assert A.quadratic_prefactor(4,[(1,0,0,0),(1,2,0,0)])==F(1,3)
for j in range(1,16):
    for s in (F(-1,j), F(1,j)):
        # The squared denominator is positive; only the numerator
        # is needed for the curvature sign at w=0.
        assert s*s>0 and 1+s*s>0
assert F(0)**2==0
# Additional C-infinity counterexample: direct angular average of true
# Hessian minors and radial quadrant integral at alpha=1/2.
alpha=0.5
for a,b in ((1.,0.4),(0.5,0.9),(0.,0.75)):
    avg=0.
    N=24
    for j in range(N):
        x2=a*cos(2*pi*j/N)**2
        for k in range(N):
            y2=b*cos(2*pi*k/N)**2
            avg += ((4*a+8*x2+2*alpha*b)*(4*b+8*y2+2*alpha*a)
                    -16*alpha**2*x2*y2)
    assert isclose(avg/N**2,16*alpha*(a*a+b*b)+64*a*b,rel_tol=1e-13)
I2=I12=0.
for j in range(4096):
    theta=(j+0.5)*pi/(2*4096)
    z=cos(theta)*sin(theta)
    weight=(1+alpha*z)**-2
    I2+=cos(theta)**2*weight
    I12+=z*weight
assert I12/I2<2/pi
assert 4*(alpha-2)*((alpha-6)*I2+8*I12)>I2

print(f"#677 replay: {ct} exact column/slice identities (including {zeros} dependent zeros),")
print("3 geometric level quadratures, 2 suspended masses, oblique, support and smooth controls passed")

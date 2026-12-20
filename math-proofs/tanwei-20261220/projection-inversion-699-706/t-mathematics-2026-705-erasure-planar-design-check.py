"""Proof arithmetic and regression for #705. Stdlib only; no external data."""
import cmath
from fractions import Fraction as Q
from importlib.util import spec_from_file_location,module_from_spec
from itertools import combinations
from math import cos,factorial,isclose,pi,sin,sqrt
from pathlib import Path
import random
import sys
try:
    import t_tool_2026_erasure_planar_design as tool
except ModuleNotFoundError:
    name="t_tool_2026_erasure_planar_design"
    spec=spec_from_file_location(name,
        Path(__file__).with_name("t-tool-2026-erasure-planar-design.py"))
    tool=module_from_spec(spec)
    sys.modules[name]=tool
    spec.loader.exec_module(tool)


def atan_bounds(x):
    # For Machin 16 atan(1/5)-4 atan(1/239): alternating bracketing.
    def trunc(n):
        return sum(((-1)**k*x**(2*k+1)/Q(2*k+1) for k in range(n)),Q(0))
    return trunc(36),trunc(37)


def cb(mult):
    """Exact rational enclosure for cos(mult*pi), angle from 0 through pi/2."""
    a,b=atan_bounds(Q(1,5))
    c,d=atan_bounds(Q(1,239))
    lo,hi=(16*a-4*d)*mult,(16*b-4*c)*mult
    assert 0<=lo<=hi<2
    def trunc(x,n):
        return sum(((-1)**k*x**(2*k)/factorial(2*k) for k in range(n)),Q(0))
    return trunc(hi,18),trunc(lo,19)


def small_certificates():
    assert cb(Q(1,10))[0]+cb(Q(4,15))[0]-2*cb(Q(1,5))[1]>Q(1,500)
    assert cb(Q(1,12))[0]+cb(Q(13,60))[0]-2*cb(Q(1,6))[1]>Q(1,100)
    # cos(102 deg)=-cos(78 deg)
    assert cb(Q(1,5))[0]+cb(Q(11,30))[0]-cb(Q(13,30))[1]>1+Q(7,1000)
    assert cb(Q(1,6))[0]+cb(Q(3,10))[0]+cb(Q(7,15))[0]>Q(1558,1000)
    assert Q(1732,1000)**2<3
    assert 5-2*Q(1732,1000)<Q(1558,1000)
    assert cb(Q(1,5))[0]>Q(4,5)
    assert Q(7,5)**2<2 and Q(141,100)**2<2 and Q(17,12)**2>2
    assert Q(14,5)**2<8


def slow(z,r):
    m=len(z)
    stems=[]
    for j in combinations(range(m),r):
        for p in range(1<<r):
            u=tuple(j[k] for k in range(r) if p>>k&1)
            v=tuple(k for k in j if k not in u)
            g=0
            for block in (u,v):
                g+=(len(block)-abs(sum(z[k] for k in block)))/2
            stems.append(g)
    return max(0.,min(stems))


def main():
    small_certificates()
    rng=random.Random(705)
    cnt=0
    for m in range(4,15):
        for mode in range(4):
            for _ in range(6):
                phases=[rng.random()*2*pi for _ in range(m)]
                if mode==1: phases=[round(3*p/pi)*pi/3 for p in phases]
                if mode==2: phases=[1e-4*p for p in phases]
                if mode==3: phases=[pi if j%2 else 0 for j in range(m)]
                z=[cmath.exp(1j*p) for p in phases]
                for r in (3,4):
                    ans=tool.worst_survivors(z,r)
                    assert isclose(ans.lower_gain_sq,slow(z,r),rel_tol=1e-9,abs_tol=2e-14)
                    assert len(set(ans.survivors))==r
                    assert set(ans.split[0]+ans.split[1])==set(ans.survivors)
                    cnt+=1
    reg=0
    for m in range(3,151):
        for r in (3,4):
            if r==4 and m<5: continue
            a=tool.from_angles([pi*i/m for i in range(m)],r)
            assert isclose(a.inverse_constant,tool.regular_optimum(m,r),rel_tol=2e-13)
            reg+=1
    # An explicit nonregular design beating regular if all four must survive.
    x=pi/3
    q=complex(9,sqrt(19))/10
    zz=[cmath.exp(1j*x),cmath.exp(-1j*x),-q,-q.conjugate()]
    s=tool.worst_survivors(zz,4)
    assert isclose(4-2*s.lower_gain_sq,2.8,rel_tol=1e-14)
    assert s.inverse_constant<tool.from_angles([i*pi/4 for i in range(4)],4).inverse_constant
    # Sharp shared-clean data example: m=6, e=0, s=1, r=4.
    # Construct physical antipodal equal-mass laws attaining the measured gain,
    # and quantile-midpoint rows with one genuinely replaced coordinate per fit.
    m=6
    th=[pi*j/m for j in range(m)]
    a=tool.from_angles(th,4)
    dirs=[complex(cos(t),sin(t)) for t in th]
    def eigmin(indices):
        z=sum(dirs[i]**2 for i in indices)
        return cmath.exp(0.5j*cmath.phase(z)+0.5j*pi)
    u,v=map(eigmin,a.split)
    x,y=(u+v)/2,(v-u)/2
    X=[abs((x*z.conjugate()).real) for z in dirs]
    Y=[abs((y*z.conjugate()).real) for z in dirs]
    clean=list(a.survivors)
    assert isclose(sum((X[i]-Y[i])**2 for i in clean),a.lower_gain_sq,rel_tol=1e-14)
    assert isclose(min(abs(x-y),abs(x+y)),1,rel_tol=1e-14)
    i,j=sorted(set(range(m))-set(clean))
    D=[(X[k]+Y[k])/2 for k in range(m)]
    D[i],D[j]=Y[i],X[j]
    errx=sqrt(sum((X[k]-D[k])**2 for k in range(m) if k!=i))
    erry=sqrt(sum((Y[k]-D[k])**2 for k in range(m) if k!=j))
    assert isclose(errx,erry,rel_tol=1e-14)
    assert isclose(tool.ambiguity_diameter([z*z for z in dirs],0,1,errx),1,rel_tol=1e-14)
    print("PASS exact rational trigonometric comparisons; %d exhaustive comparisons, "
          "%d regular designs; m=4 countercontrol; attained m=6 unknown-error diameter"
          %(cnt,reg))


if __name__=="__main__":
    main()

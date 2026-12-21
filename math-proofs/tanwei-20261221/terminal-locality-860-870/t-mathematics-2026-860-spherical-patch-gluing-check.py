"""Cold replay for #860; standalone A383 is the sole dependency."""
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path
a=run_path(str(Path(__file__).with_name("t-tool-2026-spherical-patch-retraction.py")))

# Exact rational ball intersection, including zero slack and a separated control.
c=a["power_center"](((0,0),(2,0)),(1,1))
assert c["center"]==(1,0) and c["level"]==0
assert a["power_center"](((0,0),(2,0)),(F(99,100),1))["level"]>0
x=(F(0),F(3,4)); C=((-1,0),(1,0),(0,2))
v=a["power_center"](C,tuple(a["q"](a["sub"](p,x)) for p in C))
assert v["center"]==x and v["level"]==0 and len(v["support"])==3

def rotate(x,sgn):
    cos,sin=F(35,37),F(12,37)*sgn
    return (cos*x[0]-sin*x[1],sin*x[0]+cos*x[1])

def patches(cover,pins,vary=True):
    X=[]
    for s,part in enumerate(cover["parts"]):
        targets={pins[i] for i in part if i in pins}
        assert len(targets)<=1
        x=next(iter(targets),((1,0),(0,1),(-1,0),(0,-1))[s%4])
        X.append({i:pins.get(i,rotate(x,(-1)**(i+s)) if vary else x) for i in part})
    return X

cases=[]
for n in (7,12,17,23,31):
    for L in (F(3,2),F(9,4)):
        es=[(i,i+1,F(3+i%3,4)) for i in range(n-1)]
        cases.append((a["tree_bands"](n,es,L,root=n//3),{0:(1,0),n-1:(-1,0)},True))
n=31; es=[((i-1)//2,i,F(1)) for i in range(1,n)]
cases.append((a["tree_bands"](n,es,F(3,2)),{15:(1,0),23:(0,1)},False))
# Global sphere cannot meet both antipodal radius-1 constraints at the middle.
cases.append((a["tree_bands"](3,[(0,1,1),(1,2,1)],F(3,4)),{0:(1,0),2:(-1,0)},True))
for cover,ends,shift in cases:
    X=patches(cover,ends,vary=cover["n"]>3)
    ans=a["spherical_glue"](cover,X,ends,1,shift=shift)
    assert ans["edge_bound2"]==1+(1+int(shift))*cover["gamma"]**2
    assert ans["observed_edge_bound2"]<=ans["edge_bound2"]
    assert all(ans["points"][i]==p for i,p in ends.items())
    Y=ans["points"]; D=ans["hilbert_dist2"]
    assert all(a["q"](a["sub"](Y[i],Y[j]))<=s for (i,j),s in D.items())

cover,ends,_=cases[-1]
try:
    a["spherical_glue"](cover,patches(cover,ends,False),ends,1,shift=False)
except ValueError as e:
    assert "contraction" in str(e)
else:
    raise AssertionError("uncentered lift incorrectly kept antipodal endpoint metric")

print(f"PASS: {len(cases)} rational compiled spherical covers, 3 active-set controls,"
      " and antipodal no-shift countercontrol.")

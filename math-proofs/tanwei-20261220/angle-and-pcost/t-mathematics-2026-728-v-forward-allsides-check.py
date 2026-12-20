"""#728/A251 author replay with stdlib exact certificates."""
import sys,random
from pathlib import Path
from fractions import Fraction as F
if "v_forward_allsides" not in sys.modules:
    from importlib import util
    p=Path(__file__).with_name("t-tool-2026-v-forward-allsides.py")
    spec=util.spec_from_file_location("v_forward_allsides",p)
    m=util.module_from_spec(spec);sys.modules[spec.name]=m;spec.loader.exec_module(m)
from v_forward_allsides import transport,mirror_atomic,mirror_histogram,pair_saving,cross
count=0
# Compare independently solved full and restricted finite programs at varied
# angles, including outside the sharp #727 common-radius sector.
rng=random.Random(728)
for n in (2,3,4):
    for p in (2,4,6):
        for k in (F(-1,2),F(2,5),F(4,5)):
            u=tuple(F(i+1,n) for i in range(n))
            v=[rng.randrange(1,8) for _ in u]
            R=list(zip(u,(F(w,sum(v)) for w in v)))
            E=[(u[0],F(1,6)),(u[-1],F(1,3))]
            z=mirror_atomic(p,k,R,E);S,T=z["source"],z["target"]
            def cost(i,j):
                a,x,_=S[i];b,y,_=T[j]
                return abs(x-y)**p if a==b else cross(p,k,x,y)
            zz=transport([w for _,_,w in S],[w for _,_,w in T],cost)
            assert zz["cost"]==z["cost"]
            assert all(S[i][0]!=1 or T[j][0]!=0 for i,j in zz["plan"])
            count+=1
# Certified quantum test of the distinct nonquadratic finite-amount result.
for n in (6,10,16):
    z=mirror_histogram([(0,0),(1,1)],4,F(3,4),[(1,F(1,9))],n)
    assert z["lo"]<=F(7,2880)<=z["hi"]
    assert z["mean_radial_quantization"]==F(1,4*n)
    count+=1
# Unknown forward marginals still cannot force either diagonal or
# global antitone self-couplings in this physical three-atom case.
assert pair_saving(4,F(2,5),1,F(11,10))==F(1313,250000)
assert pair_saving(4,F(2,5),1,5)==-F(832,25)
assert pair_saving(4,F(2,5),F(11,10),5)<0
t=F(20,21); h=2*t/(1-t)
assert h==40 and h/3-1>1
for n in (6,10):
    z=mirror_histogram([(0,0),(5,1)],4,F(2,5),[(1,t/3),(F(11,10),t/3),(5,t/3)],n)
    cfg=z["discrete"]
    S,T=cfg["source"],cfg["target"]
    assert any(S[i][0]==0 and T[j][0]==1 and S[i][1]!=T[j][1] for i,j in cfg["plan"])
    assert not any(S[i][0]==1 and T[j][0]==0 for i,j in cfg["plan"])
    count+=1
# All contamination at the common apex is fixed in the discrete physical problem.
z=mirror_atomic(4,F(1,4),[(0,F(1,4)),(1,F(3,4))],[(0,F(1,2))])
assert z["cost"]==0
count+=1
print("OK:",count,"full/restricted, exact dual, histogram and block-counterexample checks")

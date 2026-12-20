"""#725/A248 exact author replay."""
from fractions import Fraction as F
from pathlib import Path
from itertools import combinations_with_replacement
import sys
if "v_pollution_contact" not in sys.modules:
    from importlib import util
    p=Path(__file__).with_name("t-tool-2026-v-pollution-contact.py")
    spec=util.spec_from_file_location("v_pollution_contact",p)
    m=util.module_from_spec(spec);sys.modules[spec.name]=m;spec.loader.exec_module(m)
from v_pollution_contact import beta_bracket,side_brackets,core_bracket,solve_grid,contact_bracket,escape_modes
count=0
for s in (3,4,5,8):
    b=beta_bracket(s,8);B=beta_bracket(s,32)
    assert 0<b[0]<=B[0]<=B[1]<=b[1]
    for a,c in ((s,s),(s,s*2**s),(s*2**s,s)):
        L,R=side_brackets(s,a,c,48)
        T=core_bracket(s,a,c,48)
        assert 0<L[0]<=L[1] and 0<R[0]<=R[1]
        assert L[0]+R[0]<=T[0]<T[1]<=L[1]+R[1]
        count+=1
# Independent enumerate all grid profiles with exact 3/2 powers here:
# square-grid candidates are not needed; bound each algebraic power more
# tightly with 60 output bits, then bracket the finite optimum directly.
from v_pollution_contact import root_bounds
for n in (1,2,3):
    rows=[(F(i+1,n+1),F(i,5),F(1,20),(F(i+1),F(i+1)),(F(2),F(2))) for i in range(n)]
    for b in (F(0),F(2),F(8)):
        grid=10
        cand=sorted({F(j,grid) for j in range(grid+1)}|{r[1] for r in rows})
        V=[]
        for q in combinations_with_replacement(cand,n):
            if any(qi<row[1] for qi,row in zip(q,rows)):continue
            l=r=b*rows[-1][0]**2;old=F(0)
            for qi,(u,P,m,L,R) in zip(q,rows):
                a=root_bounds((qi-P)**6,4,60);c=root_bounds(max(0,qi-P-m)**6,4,60)
                l+=L[0]*a[0]+R[0]*c[0]-b*(u*u-old*old)*qi
                r+=L[1]*a[1]+R[1]*c[1]-b*(u*u-old*old)*qi
                old=u
            V.append((l,r))
        z=solve_grid(4,b,rows,grid)
        assert z["lo"]<=min(v[0] for v in V)<=min(v[1] for v in V)<=z["hi"]
        count+=1
# Exact contact algebra: with L=R=1, radius 1/2 and b=3/2, inside
# atom m=1 uses q=1/16; outside atom m=0 uses q=1/64.
for m,q,ref in ((F(1),F(1,16),F(47,128)),(F(0),F(1,64),F(191,512))):
    # V=b/4 + K q**(3/2) - (b/4)*q; K=1 for contact, 2 outside.
    z=solve_grid(4,F(3,2),[(F(1,2),F(0),m,(F(1),F(1)),(F(1),F(1)))],64)
    assert ref==F(3,8)-(F(1,8))*q
    assert z["grid_profile"]==(q,) and z["hi"]==ref
    count+=1
# Full oracle with pollution before every active bottleneck: true zero.
r=contact_bracket(4,1,[(F(1,2),4,4,1,0)],grid=32,subdiv=16)
assert r["lo"]==r["hi"]==0
count+=1
for bad in ([(F(1,2),4,4,F(1,2),F(2,3))],
            [(F(1,3),4,4,F(1,4),F(1,4)),(F(1,2),4,4,F(1,4),0)]):
    try: contact_bracket(4,1,bad,grid=8,subdiv=8)
    except ValueError:count+=1
    else:raise AssertionError("inconsistent pollution accepted")
r=escape_modes(4,20,F(1,2),4,4,grid=256,subdiv=48)
assert r["inward"]["lo"]==r["inward"]["hi"]==0
assert 0<r["at_site"]["lo"]<=r["at_site"]["hi"]<r["outward"]["lo"]
count+=1
print("OK:",count,"beta nests, exact contact, brute chain and validation checks")

"""Cold author replay for #830; store A353 beside this file."""
from fractions import Fraction as F
from pathlib import Path
from random import Random
import runpy
A=runpy.run_path(str(Path(__file__).with_name("t-tool-2026-parallel-port-fits.py")))
local,glue,diamond,path,ER=(A[x] for x in
    ("local","glue","diamond","path2_equal","network_er"))
rng=Random(830353)

def direct_check(d):
    w=[(i,j,x) for i,j,r,x in d["edges"]]
    pairs=[(i,j) for i,j,r,x in d["edges"]]+[(0,1)]
    es=ER(d["n"],w,pairs)
    assert es[-1]==d["T"]
    for (i,j,r,x),y in zip(d["edges"],es):
        assert (y==r if x>0 else y<=r)

cases=0
for T,ell,expected in ((F(4,5),F(26,45),True),(F(1),F(1),False),
                       (F(6,5),F(12,5),False)):
    d=glue((diamond(1,F(3,2),T),path(ell,T)))
    assert d["T"]==T and d["strict"]==expected
    direct_check(d)
    cases+=1
assert local(diamond(1,F(3,2),F(6,5)))["effective"][-1]==F(7,5)
assert local(diamond(1,F(3,2),F(6,5)))["fraction"]==F(6,7)

np=0
for alpha,beta in ((1,F(3,2)),(1,1),(1,F(4,3)),(1,4),(3,F(13,4)),(2,F(5,11))):
    alpha,beta=F(alpha),F(beta)
    T0=(4*alpha-beta)/2 if 3*beta<4*alpha else 4*alpha/3
    old=None
    for j in range(1,41):
        T=T0*F(j,40)
        B=local(diamond(alpha,beta,T))
        assert B["T"]==T
        if old is not None:
            g0=old["block"][2]; g1=B["block"][2]
            assert 0<1/old["T"]-1/T<=g0-g1
            assert old["c"]<=B["c"] and old["fraction"]<B["fraction"]
        if j<40 and j%5==0:
            ell=T*(1+1/(1-B["fraction"]))/4
            d=glue((B["block"],path(ell,T)))
            assert d["strict"]==B["strict"]
            direct_check(d); cases+=1
        old=B; np+=1

# At the endpoint of the shared root, one entire genuine subblock may be
# disconnected while the glued graph remains connected and KKT is valid.
off=(3,((0,2,1,1),(2,1,4,0)),F(1,2))
live=path(1,2)
q=glue((off,live))
assert q["T"]==2 and not q["strict"]
assert q["profiles"][0]["fraction"]==0 and q["profiles"][1]["fraction"]==1
direct_check(q); cases+=1

# Arbitrary connected genuine supports, positive rational weights,
# edge data generated independently by a single full-network Laplacian.
nt=0
for _ in range(20):
    sizes=[rng.randrange(3,6) for _ in range(rng.randrange(2,5))]
    local_data=[]; G=[]; offset=2
    for n in sizes:
        E=[(i,i+1) for i in range(1,n-1)]+[(0,n-1)]
        E+=[(i,j) for i in range(n) for j in range(i+1,n)
            if (i,j)!=(0,1) and (i,j) not in E and rng.randrange(3)==0]
        W=[(i,j,F(rng.randrange(1,12),rng.randrange(1,6))) for i,j in E]
        offset0=offset
        pairs=[(i if i<2 else offset0+i-2,j if j<2 else offset0+j-2) for i,j in E]
        G.extend((i,j,w) for (i,j),(_,_,w) in zip(pairs,W))
        local_data.append((n,W,pairs))
        offset+=n-2
    T=ER(offset,G,((0,1),))[0]
    blocks=[]
    for n,W,pairs in local_data:
        own=1/ER(n,W,((0,1),))[0]
        g=1/T-own
        data=ER(offset,G,pairs)
        blocks.append((n,tuple((i,j,r,w) for (i,j,w),r in zip(W,data)),g))
    d=glue(blocks)
    assert d["T"]==T and d["strict"]
    direct_check(d); cases+=1; nt+=len(blocks)

for fx,args in ((glue,((diamond(1,F(3,2),1),path(5,1)),)),
                (glue,((diamond(1,F(3,2),1),path(1,F(4,5))),)),
                (local,((3,((0,2,1,1),(1,2,1,1)),F(1,5)),)),
                (local,((3,((0,2,1,0),(1,2,1,0)),1),))):
    try: fx(*args)
    except ValueError: pass
    else: raise AssertionError("wrong certificate accepted")
print("PASS",np,"exact loaded profiles;",cases,"global glues;",nt,
      "random positive blocks; zero bridge, terminal endpoint, mismatch and disconnected controls.")

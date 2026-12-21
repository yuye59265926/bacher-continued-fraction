"""Cold replay of #806/A329 with A328 and A329 tools in the same directory."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import comb
from pathlib import Path
from random import Random
from runpy import run_path

D=Path(__file__).parent
N=run_path(str(D/"t-tool-2026-bernstein-chords-and-slabs.py"))
T=run_path(str(D/"t-tool-2026-angle-bernstein-certificate.py"))
seg=N["segment_bernstein"]; cusp=N["cusp"]; panel=N["chord_panel"]
slabs=N["slab_rectangles"]; fan=N["fan_slabs"]; bern=T["bernstein"]


def mesh_check(r,s,e):
    b,rows=slabs(r,s,e)
    p=cusp(r,s)|{(0,0):e}
    M=list(fan(rows))
    assert sum(T["twice_area"](t) for t in M)==2*b
    E=Counter()
    for t in M:
        assert T["twice_area"](t)>0 and min(bern(p,t).values())>=0
        for i,j in ((0,1),(1,2),(2,0)):
            E[tuple(sorted((t[i],t[j])))]+=1
    for (p,q),v in E.items():
        ext=p[0]==q[0] in (0,1) or p[1]==q[1] in (0,b)
        assert v==(1 if ext else 2)
    return len(M)



def check_full_square(r,s,e):
    # Independent exact assembly: the top positive strip is solved once
    # in rescaled coordinates by A328 and glued to the specialized slabs.
    b,rows=slabs(r,s,e)
    pp={}
    for (i,j),v in cusp(r,s).items():
        for k in range(j+1):
            pp[i,k]=pp.get((i,k),F(0))+v*comb(j,k)*b**(j-k)*(1-b)**k
    top=T["build_cover"](pp,F(0))
    rect=[(L,R,a,c) for a,c,x in rows for L,R in ((F(0),x),(x,F(1)))]
    for cell in top.leaves:
        L,R,a,c=T["rectangle"](cell,1)
        rect.append((L,R,b+(1-b)*a,b+(1-b)*c))
    pts={(x,y) for L,R,a,c in rect for x in (L,R) for y in (a,c)}
    E=Counter()
    mass=F(0)
    count=0
    p=cusp(r,s)|{(0,0):e}
    for L,R,a,c in rect:
        sides=[
            sorted((x,y) for x,y in pts if y==a and L<=x<R),
            sorted((x,y) for x,y in pts if x==R and a<=y<c),
            sorted(((x,y) for x,y in pts if y==c and L<x<=R),reverse=True),
            sorted(((x,y) for x,y in pts if x==L and a<y<=c),reverse=True)]
        walk=sum(sides,[])
        center=((L+R)/2,(a+c)/2)
        for i,u in enumerate(walk):
            tri=(center,u,walk[(i+1)%len(walk)])
            a2=T["twice_area"](tri)
            assert a2>0 and min(bern(p,tri).values())>=0
            mass+=a2
            count+=1
            for i,j in ((0,1),(1,2),(2,0)):
                E[tuple(sorted((tri[i],tri[j])))]+=1
    assert mass==2
    for (p,q),v in E.items():
        boundary=any(p[j]==q[j] in (0,1) for j in (0,1))
        assert v==(1 if boundary else 2)
    return count


def run():
    rng=Random(806)
    compare=0
    for r,s in ((2,2),(3,4),(4,6),(3,5),(3,7)):
        for j in (0,2):
            p=cusp(r,s)|{(4,2):F(1,11)}
            d=max(map(sum,p))+j
            for _ in range(5):
                P=(F(rng.randrange(8),9),F(rng.randrange(4),9))
                Q=(F(rng.randrange(8),9),F(rng.randrange(4,8),9))
                R=(P[0]+1,P[1])
                bs=bern(p,(P,Q,R),d)
                assert seg(p,P,Q,d)==tuple(bs[d-k,k,0] for k in range(d+1))
                compare+=d+1
    pair=0
    for r,s,D,h in ((2,2,4,200),(3,3,7,200),(3,4,6,900),(3,4,8,1400),
                    (4,5,8,500),(4,6,8,1000)):
        eps=F(1,2**h)
        out=panel(r,s,eps,D)
        pts=out["points"]
        assert len(pts)>=2
        for i,j in combinations(range(len(pts)),2):
            val=seg(cusp(r,s),pts[j],pts[i],D)[out["index"]]
            assert val+eps<0
            pair+=1
    r,s,d=3,4,6
    k=s+1
    kap=F(1,4)
    core=kap**2*F(comb(k,2),comb(d,2))-2*kap/F(comb(d,k))
    coeff=2*F(comb(d-k,2*r-k),comb(d,2*r))
    assert core == -F(1,24) and coeff==2
    def at(b,t):
        a=t*b**3
        return seg(cusp(r,s),(kap*a**s,a),(kap*b**s,b),d)[k]/b**(2*s)
    threshold=0
    for t in [F(1,192),F(1,16),F(1,4)]:
        lim=core+coeff*t
        for h in (6,12,18):
            val=at(F(1,2**h),t)
            assert abs(val-lim)<F(1,1000)
            assert (val<0)==(lim<0)
            threshold+=1
    # Extra check strictly below the explicit crossover t=1/48.
    assert at(F(1,2**14),F(1,96))<0
    h=8
    b=F(1,2**h)
    lam=F(1,8)
    a=lam*b
    assert min(seg(cusp(r,s),(kap*a**s,a),(kap*b**s,b),d))>0
    for r,s in ((2,2),(3,4),(4,6)):
        p=cusp(r,s)
        d=max(map(sum,p))
        tri,idx,val=T["boundary_probe"](p,d,s,0,F(1,2),(F(1,4),F(1,3)))
        assert val == -2*tri[2][0]*tri[1][1]**s/(d*comb(d-1,s))<0
    for r,s in ((2,3),(3,5),(3,6),(3,7)):
        p=cusp(r,s)
        b=F(1,4)
        o=(F(0),F(0)); E=(b,F(0));U=(b,b);W=(b/2,b);V=(F(0),b)
        for tri in ((o,E,U),(o,U,W),(o,W,V)):
            assert min(bern(p,tri).values())>=0
    # #805's full family genuinely includes Sloth's strict higher weighted tail.
    sloth={(4,0):21,(3,1):24,(3,0):-36,(2,2):18,(2,1):-24,
           (2,0):18,(1,3):12,(1,2):-12,(0,4):30}
    kap=F(1,24)
    for b in (F(1,2**8),F(1,2**11),F(1,2**15)):
        a=b/2**14
        assert seg(sloth,(kap*a*a,a),(kap*b*b,b),4)[3] < 0
    triangles=sum(mesh_check(r,s,F(1,2**h)) for r,s,h in
                  ((3,4,50),(3,4,180),(4,5,100),(4,6,100),(5,8,120),(3,4,280)))
    complete=check_full_square(3,4,F(1,2**96))
    print("PASS #806/A329:",compare,"independent segment coefficients;",pair,
          "incompatible pairs;",triangles,"certified conforming slab triangles;",
          threshold+1,"crossover controls;",complete,"full-square triangles;",
          "constant-regime, geometric-failure and Sloth controls")
    for h in (64,256,1024,4096):
        e=F(1,2**h)
        print("h",h,
            "linear panel",len(panel(3,3,e)["points"]),
            "log-log panel",len(panel(3,4,e)["points"]),
            "slab rows",len(slabs(3,4,e)[1]))

if __name__=="__main__":
    run()

"""A300 author replay, independent original-coordinate and graph checks."""
from fractions import Fraction as F
from itertools import combinations, product
import random
import runpy
from pathlib import Path

if "Grouped" not in globals():
    api=runpy.run_path(str(Path(__file__).with_name("t-tool-2026-exposed-depth-completion.py")))
    Grouped=api["Grouped"]
    color_instance=api["color_instance"]
    coloring_parameters=api["coloring_parameters"]
    decode_coloring=api["decode_coloring"]


def truth(h,b,x):
    # Direct threshold DFS, no grouped graph/minimum lift.
    H=[F(a)+(0 if g is None else x[g]) for a,g in h]
    if any(v<0 for v in H):
        return False
    U=[]; L=[]
    for (i,j),(l,u) in b.items():
        if l>H[i]+H[j] or u is not None and abs(H[i]-H[j])>u:
            return False
        if u is not None:
            U.append((i,j,H[i]+H[j]-u))
        if l>0:
            L.append((i,j,H[i]+H[j]-l))
    for i,j,cap in L:
        seen={i}; todo=[i]
        while todo:
            v=todo.pop()
            for p,q,w in U:
                a=q if p==v else p if q==v else None
                if a is not None and a not in seen and w>cap:
                    seen.add(a); todo.append(a)
        if j in seen:
            return False
    return True


def arrangement_full(h,box,b):
    # Brute vertices in the true unreduced dimension, independent 1D/2D solver.
    k=len(box)
    hs=set()
    atom=[(F(a),tuple(int(g==j) for j in range(k))) for a,g in h]
    def plus(v,w,s=1):
        return (v[0]+s*w[0],tuple(a+s*b for a,b in zip(v[1],w[1])))
    def add(v):
        if any(v[1]):
            hs.add(v)
    for i,(a,c) in enumerate(box):
        u=tuple(int(i==j) for j in range(k))
        add((-F(a),u)); add((-F(c),u))
    for v in atom:
        add(v)
    up=[]; low=[]
    for (i,j),(l,u) in b.items():
        a=atom[i]; c=atom[j]
        hsum=plus(a,c)
        if u is not None:
            up.append((hsum[0]-u,hsum[1]))
            for d in (plus(a,c,-1),plus(c,a,-1)):
                add((d[0]-u,d[1]))
        if l:
            q=(hsum[0]-l,hsum[1])
            low.append(q); add(q)
    for v,w in product(up,low):
        add(plus(v,w,-1))
    def points():
        if k==0:
            yield ()
        elif k==1:
            for a,(b,) in hs:
                yield (-a/b,)
        elif k==2:
            for (a,(b,c)),(d,(e,f)) in combinations(hs,2):
                det=b*f-c*e
                if det:
                    yield ((c*d-a*f)/det,(a*e-b*d)/det)
        else:
            raise ValueError("small test")
    return any(all(a<=t<=b for t,(a,b) in zip(x,box)) and truth(h,b,x)
               for x in points())


def separated_cover(x,s):
    return all(min(x[i:i+3])<=1+2*s for i in range(0,len(x),3))


def separated_conflicts(x,E,s):
    return all(max(x[3*i+c],x[3*j+c])>=3-2*s for i,j in E for c in range(3))


def main():
    h=[(20,0),(20,2),(20,None),(20,0),(20,1),(22,1),(20,2)]
    b={(0,1):(0,31),(1,2):(0,31),(0,2):(31,None),
       (3,4):(0,1),(5,6):(0,1)}
    P=Grouped(h,[(0,4)]*3,b)
    assert P.exposed==(1,)
    for z in [F(0),F(1,2),F(1),F(3,2),F(4)]:
        x=P.lift([z])
        assert x==(z,max(F(0),z-1),max(F(1),z))
        assert truth(h,b,x)==(z>=1)
    ans=P.solve_small_exposure()
    assert ans is not None and ans[0]>=1
    # Drop L slightly versus make it impossible; nuisance points still force z.
    bad=dict(b); bad[0,2]=(F(125,4),None)
    assert Grouped(h,[(0,4)]*3,bad).solve_small_exposure() is None
    # Fractional singleton of exposed parameter.
    J=Grouped([(20,0),(20,None),(20,0),(20,None)],[(0,4)],
              {(0,1):(F(81,2),None),(2,3):(0,F(1,2))})
    assert J.solve_small_exposure()==(F(1,2),)
    assert J.completion((F(49,100),)) is None
    assert J.completion((F(51,100),)) is None

    rng=random.Random(777)
    arr=grids=yescases=0
    for tt in range(240):
        k=1+rng.randrange(3)
        box=[(0,3)]*k
        h=[(rng.randrange(-1,10),rng.choice([None,*range(k)]))
           for _ in range(2+rng.randrange(4))]
        b={}
        for i,j in combinations(range(len(h)),2):
            if rng.randrange(4):
                l=rng.choice([0,0,0,0,2,5,8,12])
                u=None if rng.randrange(3)==0 else l+rng.randrange(0,9)
                b[i,j]=(l,u)
        P=Grouped(h,box,b)
        for p in product(range(4),repeat=len(P.exposed)):
            good=[]
            for x in product(range(4),repeat=k):
                if tuple(x[g-1] for g in P.exposed)==p and truth(h,b,x):
                    good.append(x)
            x=P.lift(p)
            y=x is not None and P.completion(x) is not None
            assert y==bool(good), (h,b,p,x,good)
            if y:
                assert truth(h,b,x) and all(all(a<=d for a,d in zip(x,t)) for t in good)
            grids+=1
        if k<=2:
            real=P.solve_small_exposure()
            t=arrangement_full(h,box,b)
            assert (real is not None)==t, (h,b,real)
            if t:
                assert truth(h,b,real)
                yescases+=1
            arr+=1

    grid=[F(i,2) for i in range(9)]
    grpoints=0
    for s in (-F(1,2),-F(1,4),F(0),F(1,4),F(1,2)):
        h,_,b=color_instance(1,(),s)
        for x in product(grid,repeat=3):
            assert truth(h,b,x)==separated_cover(x,s)
            grpoints+=1
        h,_,b=color_instance(2,[(0,1)],s)
        # Only the first color of the two vertices can meet in the low range.
        for x0,y0 in product(grid,repeat=2):
            x=(x0,0,4,y0,4,0)
            assert truth(h,b,x)==(separated_cover(x,s) and
                                  separated_conflicts(x,[(0,1)],s))
            grpoints+=1
    e=list(combinations(range(4),2))
    for bits in product((0,1),repeat=len(e)):
        E=[p for i,p in enumerate(e) if bits[i]]
        color=next((c for c in product(range(3),repeat=4)
                    if all(c[i]!=c[j] for i,j in E)),None)
        s=F(-1,4) if color is not None else F(1,4)
        if color is not None:
            h,_,b=color_instance(4,E,s)
            x=coloring_parameters(color)
            assert truth(h,b,x)
            assert decode_coloring(x,E,s)==color
        else:
            for masks in product(range(1,8),repeat=4):
                x=tuple(0 if mask>>j&1 else 4 for mask in masks for j in range(3))
                assert not separated_conflicts(x,E,s)
    h,B,b=color_instance(4,e,F(1,2))
    P=Grouped(h,B,b)
    d=P.completion([2]*12)
    assert d is not None and truth(h,b,[2]*12)
    assert min(d[i][j] for i,j in combinations(range(len(d)),2))==20
    for Q in (tuple(range(8)),tuple(range(0,len(d),9))):
        for i,j,k,m in combinations(Q,4):
            a=sorted((d[i][j]+d[k][m],d[i][k]+d[j][m],d[i][m]+d[j][k]))
            assert a[1]==a[2]
    print(f"PASS: {grids} nuisance pin tests, {arr} original arrangement "
          f"comparisons ({yescases} yes), {grpoints} rational gadget probes, "
          "64 labelled graphs on 4 vertices; exact half-unit gap endpoint.")


if __name__=="__main__":
    main()

"""Cold replay #808/A331. Keep the A331 tool in the same directory."""
from fractions import Fraction as F
from pathlib import Path
from random import Random
from runpy import run_path

N=run_path(str(Path(__file__).with_name("t-tool-2026-exact-pwl-value-probes.py")))
recover,env=N["recover"],N["envelope"]
clip=N["crossing"]

def fixture(knots,slopes,b=F(0)):
    out=[(slopes[0],b)]
    for i,t in enumerate(knots):
        b+=(slopes[i]-slopes[i+1])*t
        out.append((slopes[i+1],b))
    return tuple(out)

def direct(lines,x):
    # independent piecewise evaluation from actual adjacent crossings.
    i=next((i for i,(p,q) in enumerate(zip(lines,lines[1:]))
            if x*(q[0]-p[0])<=p[1]-q[1]),len(lines)-1)
    m,b=lines[i]
    return m*x+b

def check_recovery(lines,setting):
    fun=lambda x:direct(lines,x)
    if setting==0:
        z=recover(fun,endpoint_lines=(lines[0],lines[-1]))
        assert len(z.queries)<=(1 if len(lines)==1 else 3*len(lines)-5)
    else:
        lo,hi=lines[0][0]-(setting in (1,3)),lines[-1][0]+(setting in (1,2,3))
        kw={} if setting!=3 else {"endpoint_values":(fun(0),fun(1))}
        z=recover(fun,slope_bounds=(lo,hi),**kw)
        assert len(z.queries)<=(3*len(lines)+1)-(2 if setting==3 else 0)
    assert z.lines==lines
    assert z.knots==tuple(clip(p,q) for p,q in zip(lines,lines[1:]))
    assert len(set(x for tag,x,y in z.queries))==len(z.queries)
    assert all(fun(x)==y for x,y in z.samples)
    for tag,*rest in z.proofs:
        if tag=="line":
            a,b,c,(m,d)=rest
            assert a<b<c
            assert all(fun(x)==m*x+d for x in (a,b,c))
    return z

def run():
    rng=Random(808)
    cases=0
    attained=set()
    for k in range(2,15):
        for _ in range(25):
            knots=[F(i,2**14) for i in sorted(rng.sample(range(1,2**14),k-1))]
            slopes=[F(i,7) for i in sorted(rng.sample(range(-150,151),k))]
            p=fixture(knots,slopes,F(rng.randrange(-30,31),13))
            for s in range(4):
                z=check_recovery(p,s)
                if s==0 and len(z.queries)==3*k-5:
                    attained.add(k)
                cases+=1
    for p in (((F(3),F(-2)),),fixture((F(1,2),),(F(-1),F(2)))):
        for s in range(4):
            check_recovery(p,s)
            cases+=1
    tiny=0
    for e in (80,300,1500):
        w=F(1,2**e)
        for offset in (F(0),F(1,2)):
            p=fixture((offset+w,offset+2*w,offset+3*w),(F(-3),F(-1),F(1),F(5)))
            for s in (0,1,3):
                check_recovery(p,s)
                tiny+=1
    ncoll=0
    for n in (0,1,2,10,100,200):
        xset=tuple(F(i,10000) for i in rng.sample(range(1,10000),n))+(F(0),F(1),F(1,2))
        a,b=N["fixed_panel_collision"](xset)
        assert a[0]==b[0] and a[-1]==b[-1]
        assert all(direct(a,x)==direct(b,x) for x in xset)
        c0=clip(a[0],a[1])
        assert any(direct(a,x)!=direct(b,x) for x in (c0,clip(b[0],b[1])))
        a,b=N["unknown_bound_collision"](xset)
        assert all(direct(a,x)==direct(b,x) for x in xset)
        assert direct(a,clip(a[0],a[1])/2)!=direct(b,clip(a[0],a[1])/2)
        ncoll+=2
    # Rational full-dimensional adversary premise: fixed end slope/intercept
    # admits arbitrary k via symmetric, equal jumps around the fixed crossing.
    span=0
    for k in (2,3,4,10,20):
        pivot=F(3,7)
        knots=[pivot+F(2*j-(k-2),100) for j in range(k-1)]
        p=fixture(knots,tuple(F(i,k-1) for i in range(k)))
        assert p[0]==(0,0) and p[-1]==(1,-pivot)
        for i,(c,d) in enumerate(zip([F(0)]+knots,knots+[F(1)])):
            t=(c+d)/2
            assert all((p[i][0]-z[0])*t>z[1]-p[i][1] for j,z in enumerate(p) if j!=i)
            span+=1
    print("PASS #808/A331:",cases,"full recoveries;",tiny,"very short piece cases;",
          ncoll,"panel collisions;",span,"strict active end-fixed controls")
    print("Rational tested k attaining sharp 3k-5:",sorted(attained))
    assert attained==set(range(2,15))

if __name__=="__main__":
    run()

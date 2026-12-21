"""Cold replay #809/A332, with same-directory A331 and A332."""
from fractions import Fraction as F
from pathlib import Path
from random import Random
from runpy import run_path

N=run_path(str(Path(__file__).with_name("t-tool-2026-pwl-one-sided-anchor.py")))
recover,branches=N["endpoint_recover"],N["duplicate_second_branches"]

def cuts(p):
    return tuple((u[1]-v[1])/(v[0]-u[0]) for u,v in zip(p,p[1:]))

def fval(p,x):
    for (m,b),z in zip(p,cuts(p)+(F(1),)):
        if x<=z:
            return m*x+b
    raise ValueError("outside domain")

def build(pos,slopes,inter):
    b=inter
    p=[(slopes[0],b)]
    for i,x in enumerate(pos):
        b+=(slopes[i]-slopes[i+1])*x
        p.append((slopes[i+1],b))
    return tuple(p)

def replay(p,setting,lo=None,hi=None,free=True):
    lo=p[0][0]-F(3,7) if lo is None else lo
    hi=p[-1][0]+F(7,13) if hi is None else hi
    y=(fval(p,F(0)),fval(p,F(1)))
    q=dict(slope_bounds=(lo,hi))
    if free:
        q["endpoint_values"]=y
    if setting in (1,3):
        q["left_line"]=p[0]
    if setting in (2,3):
        q["right_line"]=p[-1]
    seen=[]
    def obs(x):
        seen.append(x)
        return fval(p,x)
    got=recover(obs,**q)
    assert got.lines==p and got.knots==cuts(p)
    assert tuple(seen)==tuple(x for tag,x,z in got.queries)
    assert len(set(seen))==len(seen)
    for ev in got.proofs:
        tag,c=ev[:2]
        if tag in ("line","right-line"):
            _,a,b,c,(m,v)=ev
            assert a<b<c if tag=="line" else a>b>c
            assert all(fval(p,x)==m*x+v for x in (a,b,c))
    cost=sum(x not in (0,1) for x in seen)
    k=len(p)
    bound=0 if len(p)==1 and setting else 1 if len(p)==1 else 3*k-(2,4,4,5)[setting]
    assert cost<=bound
    if free:
        assert cost==len(seen)
    else:
        assert len(seen)-cost==(2,1,1,0)[setting]
    return cost==bound

def run():
    rng=Random(809)
    attained=[set() for _ in range(4)]
    cases=0
    for k in range(2,15):
        for trial in range(28):
            pos=[F(i,10003) for i in sorted(rng.sample(range(1,10003),k-1))]
            sl=[F(i,13) for i in sorted(rng.sample(range(-100,101),k))]
            p=build(pos,sl,F(rng.randrange(-12,12),17))
            for s in range(4):
                if replay(p,s,free=(trial%3!=0)):
                    attained[s].add(k)
                cases+=1
    assert all(k==set(range(2,15)) for k in attained)
    edges=0
    for tiny in (F(1,2**80),F(1,2**800)):
        for off in (F(0),F(1,3),F(1)-4*tiny):
            p=build([off+tiny,off+2*tiny,off+3*tiny],[-4,-1,2,7],F(2))
            for s in range(4):
                for lo,hi in ((F(-9),F(10)),(F(-4),F(7)),(F(-4),F(10)),(F(-9),F(7))):
                    replay(p,s,lo,hi)
                    edges+=1
    for s in range(4):
        assert replay(((F(1),F(2)),),s,lo=F(1,2),hi=F(3,2))
        edges+=1
    controls=0
    for x in (F(1,2),F(1,2**240),1-F(1,2**240),F(7,11)):
        for k in (2,3,7,15):
            for lo,hi,y in ((-1,1,(0,0)),(-3,4,(F(1,5),F(7,9)))):
                v,a,b=branches(x,k,(lo,hi),y)
                assert len(a)==len(b)==k
                assert all(lo<m<hi for m,c in a+b)
                assert all(fval(p,0)==y[0] and fval(p,1)==y[1] and fval(p,x)==v for p in (a,b))
                assert x<cuts(a)[0] and x>cuts(b)[-1]
                for p in (a,b):
                    cs=cuts(p)
                    assert all(u<v for u,v in zip((F(0),)+cs,cs+(F(1),)))
                assert fval(a,x/2)==a[0][0]*x/2+a[0][1]
                assert fval(b,(x+1)/2)==b[-1][0]*(x+1)/2+b[-1][1]
                controls+=1
    print("PASS #809/A332:",cases,"full oracle recoveries;",edges,
          "narrow and exact-interval cases;",controls,"two-branch exact lower controls")
    print("same k=2..14 attained in all four side-advice models")

if __name__=="__main__":
    run()

"""Cold author replay for #917/A440, Python standard library only."""
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path
from math import isqrt
import random

TOOL="t-tool-2026-target-tree-mean-transport-certificates.py"


def grid_opt(T,steps):
    """Independent grid LP: lower hull across every row, merge slopes."""
    J=[]
    for i in range(T.n):
        J.append((i,i,F(0)))
    for (a,b),l in T.E.items():
        J.extend((a,b,l*k/steps) for k in range(1,steps))
    value=F(0);mom=F(0);segments=[]
    for i in T.active:
        D=T.dist[i];w=T.w[i];opts={}
        for a,b,t in J:
            if a==b:
                z=D[a]**2; f=T.f[a]
            else:
                l=T.E[a,b]
                z=min(D[a]+t,D[b]+l-t)**2
                f=T.f[a]+(T.f[b]-T.f[a])*t/l
            opts[f]=min(opts.get(f,z),z)
        H=[]
        for x,y in sorted(opts.items()):
            while len(H)>=2 and ((H[-1][1]-H[-2][1])*(x-H[-1][0])
                >=(y-H[-1][1])*(H[-1][0]-H[-2][0])):
                H.pop()
            H.append((x,y))
        x,y=H[0];mom+=w*x;value+=w*y
        for (a,b),(c,d) in zip(H,H[1:]):
            segments.append(((d-b)/(c-a),w*(c-a)))
    assert mom<=0
    for slope,width in sorted(segments):
        z=min(width,-mom);value+=z*slope;mom+=z
        if not mom:break
    assert not mom
    return value


def square_root_interval(x,bits):
    q=1<<bits
    s=isqrt(x*q*q)
    return F(s,q),F(s+1,q)


def main():
    A=run_path(str(Path(__file__).with_name(TOOL)))
    Tree=A["TargetTreeMean"]
    # A deterministic plan CANNOT attain the optimum in this compact example.
    T=Tree([(0,1,6),(0,2,1),(0,3,3)],[0,F(1,2),F(1,2),0],0)
    E=T.at_lambda(8)
    assert E["mode"]=="exact" and E["bounds"]==(12,12)
    assert E["w1"]==F(5,2) and T.unit_capacity()=={1:F(9),2:F(0)}
    assert E["dual"]["low_moment"]==-F(1,2) and E["dual"]["high_moment"]==F(1,2)
    assert set(E["plan"])=={(1,(0,1,F(2)),F(1,2)),(2,(3,3,F(0)),F(1,4)),
                            (2,(2,2,F(0)),F(1,4))}
    assert grid_opt(T,12)==12

    # True irrational optimum with rational edges and vertex masses.
    T=Tree([(0,1,8),(0,2,1),(2,3,1),(0,4,6)],[0,F(1,2),F(1,2),0,0],0)
    E=T.solve(45)
    a,b=square_root_interval(2,120)
    lo,hi=E["bounds"]
    assert lo<10+6*a<10+6*b<hi and hi-lo<F(1,10**9)
    assert E["w1"]==F(7,2)
    C=T.audit(E["plan"])
    assert C["mean_ok"] and C["source_ok"] and C["signed_moment"]==0
    assert grid_opt(T,12)>hi

    # Same two masses with a longer appropriate direction, exactly Wp=W1.
    U=Tree([(0,1,6),(0,2,1),(2,3,4),(0,4,1)],[0,F(1,2),F(1,2),0,0],0)
    assert min(U.unit_capacity().values())>=U.theta
    assert U.at_lambda(5)["bounds"]==(F(25,4),F(25,4))
    V=Tree([(0,1,2),(1,2,3)],[0,F(1,3),F(2,3)],0)
    R=V.solve()
    assert R["mode"]=="target leaf" and R["bounds"]==(18,18) and R["w1"]==4
    assert Tree([], [1],0).solve()["bounds"]==(0,0)

    rng=random.Random(917440)
    duals=0
    for trial in range(66):
        n=2+trial%9
        E=[(j,rng.randrange(j),F(rng.randint(1,8),rng.randint(1,5))) for j in range(1,n)]
        z=[1+rng.randrange(7) for _ in range(n)]
        w=[F(x,sum(z)) for x in z]
        T=Tree(E,w,rng.randrange(n));R=T.solve(24)
        lo,hi=R["bounds"]
        C=T.audit(R["plan"])
        assert C["source_ok"] and C["mean_ok"] and C["primal"]==hi
        assert T.theta**2<=lo<=hi
        if T.heavy is not None:
            G=grid_opt(T,8)
            assert lo<=G
            if T.out:
                step=max(T.E.values())/8
                assert G-hi<=2*T.D*step+step**2+T.D**2*step/T.out
            for lam in (F(0),F(7,3),F(17,2)):
                X=T.dual(lam)
                lo0=T.audit(X["low_plan"]); hi0=T.audit(X["high_plan"])
                assert lo0["primal"]+lam*lo0["signed_moment"]==X["dual"]
                assert hi0["primal"]+lam*hi0["signed_moment"]==X["dual"]
                assert X["low_moment"]==lo0["signed_moment"]
                assert X["high_moment"]==hi0["signed_moment"]
                assert lo0["signed_moment"]<=hi0["signed_moment"]
                duals+=1
    print("PASS: split-required rational and irrational exact examples, 66 grid LP",
          "comparisons and audited transport plans,",duals,"dual endpoint witnesses.")


if __name__=="__main__":
    main()

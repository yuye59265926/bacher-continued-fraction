"""Cold author replay #916/A439. No nonstandard library or older tool."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from runpy import run_path
from collections import defaultdict
import random

TOOL="t-tool-2026-hamming-marginal-repair-envelope.py"


def dynamic(n,atom_counts,demands,M,p):
    """Independent integer-quantum transport enumerating all original submasks."""
    D={(0,)*n:0}
    for s,k in atom_counts.items():
        opts=[r for r in range(1<<n) if r&s==r]
        for _ in range(k):
            Q={}
            for z,c in D.items():
                for f in opts:
                    w=tuple(z[i]+((f>>i)&1) for i in range(n))
                    if any(a>b for a,b in zip(w,demands)):continue
                    fee=c+f.bit_count()**p
                    if w not in Q or fee<Q[w]:Q[w]=fee
            D=Q
    return F(D[tuple(demands)],M)


def compositions(n,k):
    if n==1:
        yield (k,)
    else:
        for j in range(k+1):
            for z in compositions(n-1,k-j):
                yield (j,)+z


def main():
    A=run_path(str(Path(__file__).with_name(TOOL)))
    solve,env,verify=A["solve"],A["envelope"],A["verify_plan"]
    rnd,dual,hall=A["balanced_subsets"],A["dual_value"],A["hall"]
    rng=random.Random(916439)
    for k in range(600):
        n=1+k%13
        p=[F(rng.randrange(101),100) for i in range(n)]
        Q=rnd(p);lo=sum(p).__floor__()
        assert sum(Q.values())==1 and all(s.bit_count() in (lo,lo+1) for s in Q)
        assert all(sum(v for s,v in Q.items() if s>>i&1)==x for i,x in enumerate(p))

    checks=0
    for it in range(180):
        n=1+it%4;M=2+it%7; p=1+it%4
        X=defaultdict(int)
        for _ in range(M):X[rng.randrange(1<<n)]+=1
        m=[sum(w for s,w in X.items() if s>>i&1) for i in range(n)]
        cap=[rng.randrange(M+1) for i in range(n)]
        q=[max(a-b,0) for a,b in zip(m,cap)]
        cap=[F(c,M) for c in cap];U={s:F(w,M) for s,w in X.items()}
        Z=solve(n,U,cap,p)
        assert Z["cost"]==dynamic(n,X,q,M,p)
        assert dual(n,U,Z["demands"],p,Z["dual"])==Z["cost"]
        assert verify(n,U,cap,p,Z["plan"],Z["cost"],Z["demands"])
        H=hall(n,U,cap)
        test=[]
        for s in range(1<<n):
            test.append(F(sum(q[i] for i in range(n) if s>>i&1),M)-
                        sum(w for a,w in U.items() if a&s))
        assert (H["status"]=="no")== (max(test)>0)
        if p>1: assert (Z["cost"]==F(sum(q),M))==(H["status"]=="yes")
        V=env(Z["marginals"],cap,p)
        assert V["best"]<=Z["cost"]<=V["worst"]
        gap=V["worst"]-Z["cost"]
        charges=[]
        for L in (Z["dual"],V["worst_solution"]["dual"]):
            c=A["dependence_charge"](n,U,p,L)["gap"]
            assert c==dual(n,V["worst_law"],Z["demands"],p,L)-dual(n,U,Z["demands"],p,L)
            charges.append(c)
        assert charges[0]<=gap<=charges[1]
        checks+=1

    # Exhaust the integer empirical laws at one family of fixed marginals.
    min0,max0=F(100),F(-1);cnt=0;n=3;M=6
    m=(4,4,4);cap=(F(1,2),)*3;q=(1,1,1)
    for L in compositions(1<<n,M):
        if tuple(sum(w for s,w in enumerate(L) if s>>i&1) for i in range(n))!=m:
            continue
        U={s:F(w,M) for s,w in enumerate(L) if w}
        C=solve(n,U,cap,2)["cost"]
        z=dynamic(n,{s:w for s,w in enumerate(L) if w},q,M,2)
        assert z==C
        min0=min(C,min0);max0=max(C,max0);cnt+=1
    E=env((F(2,3),)*3,cap,2)
    assert min0==E["best"] and max0==E["worst"]

    # Equal marginal median targets: exchangeable no overlap, independence, nested.
    n=4;p=(F(3,4),)*4;b=(F(1,2),)*4
    V=env(p,b,2)
    aligned=V["worst_solution"]
    X={s:F(1,4) for s in range(16) if s.bit_count()==3}
    Y={s:F(3**s.bit_count(),4**4) for s in range(16)}
    assert V["best"]==solve(n,X,b,2)["cost"]==1
    assert solve(n,Y,b,2)["cost"]==F(129,128)
    assert V["worst"]==F(3,2) and not verify(n,V["worst_law"],b,2,
                                              aligned["plan"],F(1))
    H=hall(n,V["worst_law"],b)
    assert H=={"status":"no","coordinates":(0,1,2,3),"needed":1,"available":F(3,4)}

    # Quadratic powered Hamming median ratio approaches the sharp 2.
    R=[]
    for k in (4,8,16,32):
        d=k*k;r=F(1,2)+F(1,k);tot=d*(r-F(1,2))
        top=r*A["interpolate"](tot/r,2)
        R.append(top/A["interpolate"](tot,2))
    assert all(1<x<=2 for x in R) and R[-1]>F(18,10)
    print("PASS: 600 balanced roundings,",checks,"independent transport/Dual/Hall audits,",
          cnt,"same-marginal empirical laws, and exact 4-coordinate median controls.")


if __name__=="__main__":
    main()

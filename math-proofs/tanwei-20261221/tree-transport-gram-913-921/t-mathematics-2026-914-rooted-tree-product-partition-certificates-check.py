"""Cold replay #914/A437. Exact C5 global width also imports A436."""
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from runpy import run_path
import random

HERE=Path(__file__)
TOOL="t-tool-2026-rooted-tree-product-partition-certificates.py"
TREE="t-tool-2026-tree-product-split-cone-certificates.py"


def binary_table(n,E):
    D=[[F(0)]*(n+1) for i in range(n+1)]
    for i in range(n):D[i][n]=D[n][i]=F(1)
    for i,j in combinations(range(n),2):
        D[i][j]=D[j][i]=F(2 if (i,j) in E else 4)
    return tuple(tuple(r) for r in D)


def check_cycle(T):
    # A436 exact copositive audit: all 15,103 nonempty compatible supports.
    M=T["Menu"](6)
    alpha,beta=F(3229132284,10**9),F(344893054,10**9)
    S=[[F(0)]*6 for _ in range(6)]
    for i,j in combinations(range(6),2):
        S[i][j]=S[j][i]=alpha if i==0 else beta if (i-j)%5 in (1,4) else F(-1)
    check=M.dual_min(S)
    assert check["supports"]==15103 and check["solved"]==482
    assert check["min"]==F(941988229080911,721614032938671324400000)>0
    lo=4/(alpha+2*beta)
    assert lo==F(500000000,489864799)
    # One physical rooted tree: three arms, labels 1,2 and 5,4 on
    # the respective longer arms, and 3 alone on the middle arm.
    x=F(119811,500000); y=(1+2*x)/(2*(1+x))
    a=[F(0),F(1),1+x,y,1+x,F(1)]
    arm=[0,1,1,2,3,3]
    d=lambda i,j:abs(a[i]-a[j]) if arm[i]==arm[j] else a[i]+a[j]
    R=sum(d(0,i)**2 for i in range(1,6))
    E=sum(d(i,1+i%5)**2 for i in range(1,6))
    V=sum(d(i,1+(i+1)%5)**2 for i in range(1,6))
    assert E==2*R
    H=4*R/V
    assert H==F(1042878829190190115479364,1021739255492076317609523)
    assert 0 < H-lo < F(6,10**10)
    def rot(i,t):return 0 if i==0 else (i-1+t)%5+1
    for i,j in combinations(range(6),2):
        W=sum(F(4,V)*d(rot(i,k),rot(j,k))**2 for k in range(5))
        want=H if i==0 else 2*H if (i-j)%5 in (1,4) else 4
        assert W==want
    return lo,H


def main():
    A=run_path(str(HERE.with_name(TOOL)))
    T=run_path(str(HERE.with_name(TREE)))
    C,P,B=A["binary_axis_class"],A["partitions"],A["max_score"]
    lift,st,ev=A["lift_partition_inequality"],A["rooted_stress"],A["evaluate"]
    mix=A["mixture_table"]
    counts={}
    for n in range(1,6):
        L=list(combinations(range(n),2)); stats={"yes":0,"no":0,"unknown":0}
        for mask in range(1<<len(L)):
            E={p for k,p in enumerate(L) if (mask>>k)&1}
            Z=C(n,E); stats[Z["status"]]+=1
            if Z["status"]=="yes":
                cand=[]
                for M in Z["matchings"]:
                    I={a for e in M for a in e}
                    cand.append((F(1,2),tuple(M)+tuple((i,) for i in range(n) if i not in I)))
                assert mix(n,cand,set(L)-E)==binary_table(n,E)
            if Z["status"]=="no" and n<5:
                raise AssertionError("not possible in the claimed small axis class")
        counts[n]=stats
    assert counts[5]=={"yes":221,"no":152,"unknown":651},counts

    n=5
    E={tuple(sorted((i,(i+1)%n))) for i in range(n)}
    FBD=set(combinations(range(n),2))-E
    w={e:1 for e in E}
    assert B(n,w,FBD)["bound"]==2
    W=lift(n,w,FBD)
    assert W["bound"]==2 and W["penalty"]==1
    Z=st(n,W["weights"],FBD,0,F(1,100))
    D=binary_table(n,E)
    assert ev(Z["stress"],D)==-F(2,5)
    # Disconnected saturation graph: 2 tripods are a genuine positive, even
    # though the allowed-edge clique partition rule at common radii would fail.
    K={(i,j) for i in range(3) for j in range(3,6)}
    assert C(6,K)["status"]=="unknown"
    F2=set(combinations(range(6),2))-K
    assert B(6,{(0,j):1 for j in range(3,6)},F2)["bound"]==1
    # Random true R-tree positive controls, nonuniform rooted radii allowed.
    rng=random.Random(914437)
    M=T["Menu"](6); supports=tuple(M.supports())
    for _ in range(80):
        I=rng.choice(supports)
        d=M.from_factors([(F(rng.randint(1,8),9),tuple(
            F(rng.randint(1,9),rng.randint(1,9)) if k in I else F(0)
            for k in range(len(M))))])
        assert ev(Z["stress"],d)>=0
    for _ in range(20):
        w={e:F(rng.randrange(-4,8),2) for e in combinations(range(5),2)}
        X=st(5,w,E,0,F(1,5))
        I=rng.choice(supports)
        d=M.from_factors([(1,tuple(F(k in I) for k in range(len(M))))])
        assert ev(X["stress"],d)>=0
    L,H=check_cycle(T)
    print("PASS: 1099 binary graph windows through 5 axes, 100 radial stress tree controls,")
    print("15103 exact C5 dual supports, 5 rotated upper factors; rho in",L,H)


if __name__=="__main__":
    main()

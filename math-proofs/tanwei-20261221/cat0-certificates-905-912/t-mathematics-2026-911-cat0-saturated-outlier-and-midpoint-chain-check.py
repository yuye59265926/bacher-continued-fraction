"""Cold author replay for #911. The tool, this file, and Python stdlib suffice."""
from fractions import Fraction as F
from itertools import combinations, permutations
from pathlib import Path
from runpy import run_path
import random

TOOL="t-tool-2026-cat0-saturated-outlier-and-midpoint-chain.py"


def expand(r2,C,G):
    return [[0 if i==j else 4*r2[u] if u==v else C[u][v]
             for j,v in enumerate(G)] for i,u in enumerate(G)]


def quartet(D,i,k,j,l):
    A,B = F(D[i][k]), F(D[j][l])
    C,U,V,W = F(D[i][j]),F(D[k][j]),F(D[i][l]),F(D[k][l])
    p,q,w = U-C-A,V-C-B,W+C-U-V
    # Optimize one variable analytically on each of four edges.
    clip=lambda x: min(F(1),max(F(0),x))
    cand=[(clip(-(p+w*t)/(2*A)),t) for t in (0,1)]
    cand += [(s,clip(-(q+w*s)/(2*B))) for s in (0,1)]
    det=4*A*B-w*w
    if det:
        s,t=(w*q-2*B*p)/det,(w*p-2*A*q)/det
        if 0 <= s <= 1 and 0 <= t <= 1:
            cand.append((s,t))
    return min(C+A*s*s+B*t*t+w*s*t+p*s+q*t for s,t in cand)


def audit(D):
    n=len(D)
    for i,j,k in permutations(range(n),3):
        X,Y,Z=F(D[i][j]),F(D[i][k]),F(D[k][j])
        z=X-Y-Z
        assert z<=0 or z*z<=4*Y*Z
    slacks=[]
    for i,j,k,l in combinations(range(n),4):
        slacks += [quartet(D,i,j,k,l),quartet(D,i,k,j,l),quartet(D,i,l,j,k)]
    return len(slacks),min(slacks)


def instrument():
    A=run_path(str(Path(__file__).with_name(TOOL)))
    S,AIC,LAY=A["saturated_outlier"],A["inflated_axis_check"],A["axis_layers"]
    roots=A["sqrt_bounds"]
    GAPS,AP=A["anchor_path_gap"],A["search_anchor"]
    CMC,MC=A["midpoint_chain"],A["search_midpoint_chain"]
    rng=random.Random(911434)
    cnt=0
    for turn in range(240):
        n=3+turn%7
        r=tuple(F(rng.randint(1,9),rng.randint(1,5)) for _ in range(n))
        h=r[:-1]+(r[-1]+F(rng.randint(0,9),4),)
        C=[[F(0)]*n for _ in range(n)]
        for i,j in combinations(range(n),2):
            g=F(0) if j==i+1 and j<n-1 else F(rng.randint(0,10),10)
            C[i][j]=C[j][i]=h[i]*h[i]+h[j]*h[j]+2*h[i]*h[j]*g
        R=tuple(x*x for x in r)
        x=S(R,C,n-1)
        assert x["status"]=="yes" and x["H2"]>=h[-1]**2
        assert AIC(R,C,x["inflated2"])
        layers=LAY(h,C)
        assert sum(w for w,E in layers)==1
        for i,j in combinations(range(n),2):
            assert sum(w*(h[i]**2+h[j]**2 if (i,j) in E else (h[i]+h[j])**2)
                       for w,E in layers)==C[i][j]
            cnt+=1
        assert AP(R,C)["status"]=="unknown"

    # One-base-vertex degeneration, H=0 case, and strict expansion over old model.
    assert S([4,1],[[0,9],[9,0]],1)["H2"]==5
    assert S([1,1,0],[[0,2,1],[2,0,1],[1,1,0]],2)["H2"]==0
    C=[[0,2,F(25,4)],[2,0,4],[F(25,4),4,0]]
    assert S([1]*3,C,2)["H2"]==3 and not AIC([1]*3,C,[1]*3)
    assert AIC([1]*3,C,[1,1,F(9,4)])
    assert F(25,4)-4 > 4-2  # No product center: same anchor versus incompatible boxes.
    # Two center stars connected by a long segment are genuine, but no inflation fits.
    T=[[0,4,100,100],[4,0,100,100],[100,100,0,4],[100,100,4,0]]
    assert S([1]*4,T,3)["status"]=="unknown"
    assert AP([1]*4,T)["status"]=="unknown"
    assert 100>4*3

    # Sign survives no saturation even though older midpoint-center intervals overlap.
    for a,status in [(F(2),"no"),(F(201,100),"unknown")]:
        C=[[0,a,F(81,16)],[a,0,F(9,4)],[F(81,16),F(9,4),0]]
        assert S([1]*3,C,2)["status"]==status
        assert GAPS([1]*3,C,2,(0,1))>F(3,100)
        assert AP([1]*3,C)["status"]=="no"
        M=[[0,0,F(1,4)],[0,0,F(1,4)],[F(1,4),F(1,4),0]]
        for i,j in combinations(range(3),2):
            assert M[i][j]**2+2<=C[i][j]<=(M[i][j]+2)**2

    # Six-/eight-point examples; the six-point rational model is strictly inside
    # all disjoint-pair quartet inequalities at a=801/400, yet not CAT(0).
    audits=0
    for a in (F(2),F(801,400)):
        B=[[0,a,4,F(81,16)],[a,0,a,F(361,100)],[4,a,0,F(9,4)],
           [F(81,16),F(361,100),F(9,4),0]]
        for G in ([0,1,1,2,2,3],[0,0,1,1,2,2,3,3]):
            D=expand([1]*4,B,G)
            num,mn=audit(D); audits+=num
            assert mn==(0 if a==2 else F(1,400))
        D=expand([1]*4,B,[0,1,1,2,2,3])
        RHO=F(201,200)
        gap=CMC(D,0,5,[(1,2),(3,4)],RHO)["gap"]
        assert gap>F(1,400)
        ans=MC(D,0,5,rho=RHO)
        assert ans["status"]=="no" and ans["gap"]==gap and ans["path"]==((1,2),(3,4))
        assert CMC(D,0,5,[(1,2)],RHO)["status"]=="unknown"
        assert CMC(D,0,5,[(3,4)],RHO)["status"]=="unknown"
        assert (F(101,100)**2 >= RHO*a-1 and F(9,80)**2 >= RHO*a-2
                and F(9,8)**2 >= RHO*F(9,4)-1)
        assert F(101,100)+F(9,80)+F(9,8)==F(899,400)
        ans=AP([1]*4,B)
        assert ans["outlier"]==3 and ans["path"]==(0,1,2)
        if a>2:
            # A true upper bound on every one-edge anchor gap, not merely
            # failure of a lower-bound search.
            upper=[]
            for k in range(4):
                for i,j in permutations([a for a in range(4) if a!=k],2):
                    upper.append(max(F(1), roots(B[i][k])[1]-1)
                                 -roots(B[j][k]-1)[0]-roots(B[i][j]-2)[0])
            assert max(upper)<-F(1,20)
            assert ans["gap"]>F(3,100)

    # Random real Euclidean control: no generic path can reject.
    for _ in range(48):
        P=[]
        while len(P)<6:
            u=tuple(rng.randrange(-5,6) for _ in range(3))
            if u not in P: P.append(u)
        D=[[sum((x-y)**2 for x,y in zip(p,q)) for q in P] for p in P]
        assert MC(D,0,5)["status"]=="unknown"
        assert CMC(D,0,5,[(1,2),(3,4)],F(17,16))["status"]=="unknown"
    print("PASS: 240 saturated outlier plans,",cnt,"exact axis layer identities,",
          audits,"nonrepeated-pair quartet minima, 48 Euclidean controls; no independent review.")


def main():
    instrument()


if __name__ == "__main__":
    main()

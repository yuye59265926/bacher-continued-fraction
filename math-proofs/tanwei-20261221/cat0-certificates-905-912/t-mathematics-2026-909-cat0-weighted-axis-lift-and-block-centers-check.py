"""A432 author cold replay; Python standard library."""
from fractions import Fraction as F
from itertools import combinations,product
from pathlib import Path
from random import Random
from runpy import run_path

P=run_path(str(Path(__file__).with_name("t-tool-2026-cat0-weighted-axis-center-certificates.py")))
plan,replay,box,sqrt,chain,sat,psd,cert,dual,radius_dual=(P[k] for k in (
    "axis_plan","replay_axis","residual_box","sqrt_box","midpoint_chain",
    "saturation_decision","gram_psd","residual_hilbert","residual_dual_lower",
    "axis_radius_dual_lower"))


def square(n,fn):
    Q=[[F(0)]*n for _ in range(n)]
    for i,j in combinations(range(n),2):
        Q[i][j]=Q[j][i]=F(fn(i,j))
    return Q


def axis_checks():
    R=Random(909432)
    z=0
    for n in range(2,18):
        for k in range(12):
            r=[F(R.randrange(1,20),R.randrange(1,9)) for _ in range(n)]
            if k%3==0:
                r[R.randrange(n)]=F(0)
            v={(i,j):F(R.randrange(19),18) if r[i]*r[j] else F(0)
               for i,j in combinations(range(n),2)}
            D=square(n,lambda i,j:r[i]**2+r[j]**2+2*r[i]*r[j]*v[i,j])
            W=plan(r,D)
            distinct={F(0),F(1),*v.values()}
            assert len(W)==len(distinct)-1
            assert replay(r,W)==D
            a={e:F(R.randrange(0,5),3) for e in v}
            b={e:F(R.randrange(1,7),3) for e in v}
            assert radius_dual(D,a,b)<=0
            for i,j in v:
                assert sum(w for w,E in W if (i,j) in E)==v[i,j]
            # Independent length-law check via direct finite layers.
            Z=[(F(1,5),{(i,j) for i,j in v if (i+j)%2==0}),
               (F(4,5),{(i,j) for i,j in v if (i*j)%3==0})]
            E=replay(r,Z)
            assert replay(r,plan(r,E))==E
            z+=1
    r=[1,2,4]
    D=[[0,6,22],[6,0,32],[22,32,0]]
    assert replay(r,plan(r,D))==D and F(32,6)>2
    # The explicit clipped lower condition matters (this is just a rejected
    # candidate radial plan; not used as a recognition rule).
    try:
        plan([1,1],[[0,1],[1,0]])
        raise AssertionError("acute pair should not pass this axis model")
    except ValueError:
        pass
    return z


def center_checks():
    R=Random(432909)
    total=ss=0
    for k in range(160):
        n=R.randrange(3,12)
        r=[F(R.randrange(1,14),R.randrange(1,9)) for _ in range(n)]
        if k%5==0:
            r[-1]=F(0)
        # Choose honest Euclidean centers, permitting repeats/zero directions.
        X=[(R.randrange(-3,4),R.randrange(-4,5),0) for _ in r]
        L=square(n,lambda i,j:sum((a-b)**2 for a,b in zip(X[i],X[j])))
        E=square(n,lambda i,j:r[i]**2+r[j]**2+
                 2*r[i]*r[j]*F(R.randrange(17),16))
        C=square(n,lambda i,j:L[i][j]+E[i][j])
        assert cert(r,C,L) and chain(r,C) is None
        assert replay(r,plan(r,E))==E
        for _ in range(3):
            a=[R.randrange(-4,5) for _ in r]
            a[-1]-=sum(a)
            assert dual(r,C,[a])<=0
        # Saturated spanning path; all nonpath edges still vary independently.
        r=[F(k)+1 if k==0 else x for x in r]
        S=square(n,lambda i,j:r[i]**2+r[j]**2+
                 2*r[i]*r[j]*(0 if j==i+1 else F(R.randrange(17),16)))
        assert sat(r,S)=="yes" and chain(r,S) is None
        assert replay(r,plan(r,S))==S
        total+=1
        ss+=1
    # PSD check when zero pivots can occur before positive pivots.
    S=[[0,0,3],[0,0,3],[3,3,0]]
    assert psd(S)
    assert not psd([[0,0,3],[0,0,2],[3,2,0]])
    return total,ss


def obstructions():
    # False multi-block table despite all two-block restrictions admissible.
    r=[1,1,1]
    C=[[0,F(100,49),F(25,4)],[F(100,49),0,F(100,49)],
       [F(25,4),F(100,49),0]]
    assert all(C[i][j]>=r[i]**2+r[j]**2 for i,j in combinations(range(3),2))
    assert 2*F(10,7)>F(5,2)
    assert sat(r,C)=="unknown"
    W=chain(r,C)
    assert W["kind"]=="strict-chain" and W["path"]==[0,1,2]
    assert W["pair_lower"]>W["path_upper"]
    C[0][1]=C[1][0]=C[1][2]=C[2][1]=F(2)
    assert sat(r,C)=="no"
    assert chain(r,C)["path_upper"]==0
    C[0][2]=C[2][0]=F(4)
    assert sat(r,C)=="yes" and chain(r,C) is None
    # A true tree outside even an arbitrary CAT(0) product residual model.
    r=[F(2),F(1,100),F(1)]
    C=square(3,lambda i,j:(r[i]+r[j]+j-i)**2)
    assert chain(r,C) is None
    lo,hi=box(r,C)
    assert lo[0][2]==16 and hi[0][1]==F(253,50) and hi[1][2]==F(76,25)
    assert sqrt(hi[0][1])[1]+sqrt(hi[1][2])[1]<4
    # Actual vertex-distance check on the explicit weighted tree.
    labels=[(i,side) for i in range(3) for side in (0,1)]
    for (i,a),(j,b) in combinations(labels,2):
        true=r[i]+abs(i-j)+r[j]
        model=(2*r[i])**2 if i==j else C[i][j]
        assert true**2==model
    # Genuine CAT(0) non-Euclidean residual centers, then add the orthogonal
    # radial factor. The exact dual audits only exclusion of Hilbert centers.
    r=[F(1,2)]*6
    L=square(6,lambda i,j:4 if (i<3)==(j<3) else 2)
    C=square(6,lambda i,j:L[i][j]+F(1,2))
    assert not psd(L)
    E=square(6,lambda i,j:C[i][j]-L[i][j])
    assert replay(r,plan(r,E))==E
    assert residual_valid(r,C,L)
    z=[F(1,3)]*3+[F(-1,3)]*3
    assert dual(r,C,[z])==F(2,3)
    assert chain(r,C) is None
    # Axis-radius no-go is a separate statement from ambient recognition.
    D=square(4,lambda i,j:(j-i)**2)
    assert radius_dual(D,{(0,3):2},{(0,1):1,(2,3):1})==2
    D=square(4,lambda i,j:min(j-i,4-j+i)**2)
    assert radius_dual(D,{(0,2):2,(1,3):2},{(0,1):1,(1,2):1,(2,3):1,(0,3):1})==2


def residual_valid(r,C,L):
    lo,hi=box(r,C)
    return all(lo[i][j]<=L[i][j]<=hi[i][j] for i,j in combinations(range(len(r)),2))


def main():
    a=axis_checks()
    b,c=center_checks()
    obstructions()
    print(a,"nonuniform axis decompositions;",b,
          "true Hilbert center certificates and",c,"connected-saturation positives.")
    print("480 rational stresses and 192 radius-dual controls; strict chain, true tree outside product,",
          "and true CAT(0) outside Hilbert-center controls passed.")

if __name__=="__main__":
    main()

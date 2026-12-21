"""Cold author replay #794/A317. Standard library; place beside A317."""
from pathlib import Path
from random import Random
from math import sqrt
import runpy

if "spectral_frame" not in globals():
    globals().update({k:v for k,v in runpy.run_path(str(Path(__file__).with_name(
        "t-tool-2026-rank-one-spectral-frame.py"))).items()
        if not k.startswith("__")})


def matchings(U):
    if not U:
        yield ()
        return
    for j in range(1,len(U)):
        for V in matchings(U[1:j]+U[j+1:]):
            yield ((U[0],U[j]),)+V


def det(A):
    A=[list(a) for a in A]
    out=F(1)
    for i in range(len(A)):
        j=next((j for j in range(i,len(A)) if A[j][i]),None)
        if j is None:
            return F(0)
        if j!=i:
            A[i],A[j]=A[j],A[i]
            out=-out
        c=A[i][i]
        out*=c
        for j in range(i+1,len(A)):
            a=A[j][i]/c
            for t in range(i,len(A)):
                A[j][t]-=a*A[i][t]
    return out


def inverse_inf(A):
    n=len(A)
    cols=[solve(A,[int(i==j) for i in range(n)]) for j in range(n)]
    return max(sum(abs(x) for x in row) for row in zip(*cols))


def eye(n):
    return tuple(tuple(F(i==j) for j in range(n)) for i in range(n))


def transpose(A):
    return tuple(zip(*A))


def quad(A,v):
    return sum(a*v[i]*v[j] for i,row in enumerate(A) for j,a in enumerate(row))


def orthogonal(n,R):
    Q=eye(n)
    for step in range(5):
        v=tuple(R.randrange(-3,4) for i in range(n))
        if not any(v):
            continue
        s=F(sum(x*x for x in v))
        B=tuple(tuple(F(i==j)-2*v[i]*v[j]/s for j in range(n)) for i in range(n))
        Q=mul(B,Q)
    return Q


def projector(Q,idx):
    return tuple(tuple(sum(x[j]*y[j] for j in idx) for y in Q) for x in Q)


def diag_matrix(x):
    return tuple(tuple(a if i==j else F(0) for j in range(len(x))) for i,a in enumerate(x))


def run():
    nsector=0
    for n in range(2,11):
        Fr=spectral_frame(n)
        for omit in (range(n) if n%2 else (None,)):
            U=tuple(i for i in range(n) if i!=omit)
            for pairs in matchings(U):
                M=paired_diagonal_matrix(Fr,pairs)
                assert det(M)
                if n<=7:
                    assert inverse_inf(M)<=sector_inverse_bound(Fr)
                nsector+=1
    rng=Random(794)
    projections=0
    for n in range(2,10):
        Fr=spectral_frame(n)
        for r in sorted({1,n//2,n-1}):
            P=projector(orthogonal(n,rng),range(r))
            b=tuple(quad(P,v)/z for v,z in zip(Fr["frame"],Fr["norms_sq"]))
            assert projector_from_weights(Fr,b,r)==P
            projections+=1
    spectra=0
    for n in range(4,8):
        Fr=spectral_frame(n)
        Q=orthogonal(n,rng); k=n//2
        vals=(-2,1,4)
        L=(-2,)*k+(1,)+(4,)*(n-k-1)
        mu=tuple((v,L.count(v)) for v in vals)
        A=mul(mul(Q,diag_matrix(L)),transpose(Q))
        p=characteristic(A)
        obs=[spectral_weights(p,characteristic(unit_update(A,v)),mu) for v in Fr["frame"]]
        for j,v in enumerate(vals):
            P=projector(Q,[i for i,l in enumerate(L) if l==v])
            assert projector_from_weights(Fr,[row[j] for row in obs],L.count(v))==P
            spectra+=1
    lower=0
    for n in range(4,10):
        Fr=spectral_frame(n);k=Fr["k"]
        j,i=k-2,k-1
        p=Fr["primes"];a=Fr["alpha"]
        z=[F(0)]*n
        x=(1-p[i]**2)*a[i]**2
        y=-(1-p[j]**2)*a[j]**2
        s=2*max(abs(x),abs(y))
        z[2*j],z[2*j+1],z[2*i],z[2*i+1]=x/s,-x/s,y/s,-y/s
        D=diag_matrix(z)
        assert all(quad(D,v)==0 for v in Fr["frame"][:-1])
        assert quad(D,Fr["frame"][-1])!=0
        P=[[0.]*n for _ in range(n)]
        Q=[[0.]*n for _ in range(n)]
        for j in range(k):
            r=float(z[2*j])
            G=(sqrt((1+r)/2),sqrt((1-r)/2))
            H=(G[1],G[0])
            for u in range(2):
                for v in range(2):
                    P[2*j+u][2*j+v]=G[u]*G[v]
                    Q[2*j+u][2*j+v]=H[u]*H[v]
        assert max(abs(P[i][j]-Q[i][j]-float(D[i][j]))
                   for i in range(n) for j in range(n))<3e-16
        lower+=1
    print(f"PASS #794/A317: {nsector} exact signed matching sectors, "
          f"{projections} rational projectors, {spectra} eigenspace "
          f"recoveries from actual update spectra, {lower} omitted-probe controls.")

if __name__=="__main__":
    run()

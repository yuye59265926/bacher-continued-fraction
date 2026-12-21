"""Author cold check; A444 must be in the same directory; standard library."""
from fractions import Fraction as F
from pathlib import Path
from random import Random
import runpy

NAME="t-tool-2026-parallel-path-phase-gram-certificates.py"

def det(M):
    A=[list(map(F,r)) for r in M]
    ans=F(1)
    for i in range(len(A)):
        k=next((k for k in range(i,len(A)) if A[k][i]),None)
        if k is None:return F(0)
        if k!=i:A[i],A[k]=A[k],A[i];ans=-ans
        p=A[i][i];ans*=p
        for j in range(i+1,len(A)):
            t=A[j][i]/p
            for k in range(i+1,len(A)):A[j][k]-=t*A[i][k]
    return ans

def real_pd(M):
    return all(det([r[:i] for r in M[:i]])>0 for i in range(1,len(M)+1))

def embed(fi,phases):
    # Build actual Hermitian matrix over ordered pairs (real,imag).
    d=[fi.d0,fi.d1]+[a for ds,w in fi.paths for a in ds]
    n=len(d);M=[[(d[i],0) if i==j else (0,0) for j in range(n)] for i in range(n)]
    k=2
    for (ds,w),(a,b) in zip(fi.paths,phases):
        path=[0]+list(range(k,k+len(ds)))+[1];k+=len(ds)
        # Last edge phase selected so the post-Schur sign is positive.
        for j,(i,h) in enumerate(zip(path,path[1:])):
            if j+1==len(w): sg=-1 if ds else 1;z=(sg*w[j]*a,sg*w[j]*b)
            else:z=(w[j] if j==0 else -w[j],0)
            M[i][h]=z;M[h][i]=(z[0],-z[1])
    X=[[a for a,b in r] for r in M];Y=[[b for a,b in r] for r in M]
    return [X[i]+[-v for v in Y[i]] for i in range(n)]+[Y[i]+X[i] for i in range(n)]

def main():
    A=runpy.run_path(str(Path(__file__).with_name(NAME)))
    Fan=A['Fan']
    Unit=(1,0); z=(F(-3,5),F(4,5)); zb=(z[0],-z[1])
    legs=[([1],[F(1,2),F(1,2)])]*3
    f=Fan((F(13,16),F(13,16)),legs)
    W=f.pair_cos_window(0,1)
    a,b=F(-23,32),F(-7,32)
    assert f.contains_cos(W,a) and f.contains_cos(W,b)
    assert not f.contains_cos(W,a-F(1,1000)) and not f.contains_cos(W,b+F(1,1000))
    assert f.certificate({0:Unit,1:z})['ok']
    assert f.certificate({0:Unit,2:z})['ok']
    assert not f.certificate({0:Unit,1:z,2:z})['ok']
    assert not real_pd(embed(f,[Unit,z,z]))
    assert f.certificate({0:Unit,1:z,2:zb})['ranks']==(5,)
    assert real_pd(embed(f,[Unit,z,zb]))
    g=Fan((F(3,4),F(3,4)),legs)
    assert g.certificate()['ranks']==(3,)
    assert f.certificate()['ranks']==(4,5)
    m=lambda x:16*x*x-29*x+1
    lo,hi=f.spectral_bracket(steps=55)
    assert 0<lo<hi<F(1,10) and m(lo)>0>m(hi)
    # Interior singularity with positive couplings cannot be rescued.
    assert not Fan((100,100),[([0],[1,1])]).certificate()['ok']
    assert not Fan((100,100),[([1,1],[1,1,1])]).certificate()['ok']
    # Degenerate zero residual in one but not both slots.
    assert Fan((F(3,4),1),legs).certificate()['ranks']==(4,)
    # Exact checks against independently assembled Hermitian matrices.
    rng=Random(921);N=0;nt=0
    for _ in range(120):
        V=[]
        for i in range(rng.randrange(2,5)):
            k=rng.randrange(1,4)
            V.append(([F(rng.randrange(9,21),10) for _ in range(k)],
                      [F(rng.randrange(1,8),10) for _ in range(k+1)]))
        if rng.randrange(3)==0:V.append(([],[F(1,5)]))
        m=Fan((F(rng.randrange(9,24),10),F(rng.randrange(9,24),10)),V)
        phases=[rng.choice([Unit,z,zb,(0,1)]) for _ in V]
        S=m.certificate(dict(enumerate(phases)))
        # Strict PD is an independent full-matrix determinant calculation.
        assert real_pd(embed(m,phases))==(m.internals+2 in S.get('ranks',()))
        N+=1
        for i,j in [(0,1),(1,0)]:
            W=m.pair_cos_window(i,j)
            for q in (Unit,z,zb,(0,1),(-1,0)):
                assert m.contains_cos(W,q[0])==m.certificate({i:Unit,j:q})['ok'];nt+=1
    print(f"author cold: {N} independently assembled complex Gram tests, {nt} exact pair/certificate comparisons")
    print("disconnected phase arcs, incompatible individual locks, both corank boundaries, spectral bracket and singular path rejections verified")

if __name__=="__main__": main()

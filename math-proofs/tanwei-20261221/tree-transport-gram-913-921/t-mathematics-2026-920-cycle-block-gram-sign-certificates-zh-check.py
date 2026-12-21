"""Cold replay for #920. Requires A443 script in the same directory only."""
from fractions import Fraction as F
from itertools import combinations,product
from pathlib import Path
from random import Random
import runpy

NAME="t-tool-2026-cycle-block-gram-sign-certificates.py"

def det(M):
    A=[list(map(F,r)) for r in M]; n=len(A); z=F(1)
    for k in range(n):
        j=next((j for j in range(k,n) if A[j][k]),None)
        if j is None:return F(0)
        if j!=k: A[k],A[j]=A[j],A[k];z=-z
        p=A[k][k];z*=p
        for i in range(k+1,n):
            x=A[i][k]/p
            for j in range(k+1,n): A[i][j]-=x*A[k][j]
    return z

def sub(M,S):
    return [[M[i][j] for j in S] for i in S]

def quo(z,M):
    return sum(z[i]*M[i][j]*z[j] for i in range(len(z)) for j in range(len(z)))

def main():
    A=runpy.run_path(str(Path(__file__).with_name(NAME)))
    model,psd,force=A['BlockSignModel'],A['psd_or_witness'],A['induced_cycle_forces']
    a=F(2,5); b=F(49,100)
    E={(0,1):a,(1,2):a,(0,2):a}
    H=model(5, E|{(0,3):b,(0,4):b})
    assert force(5,H.W,(0,1,2)) is None
    assert H.report()['forced_good']==(0,)
    # Both triangles individually may be adverse, but not simultaneously.
    H=model(5,E|{(0,3):a,(0,4):a,(3,4):a})
    R=H.report()
    assert R['any'] and all(v[0] for v in R['one']) and not R['all']
    # Strict spectral gain at least at unit PSD threshold: rank cap breaks monotonicity.
    H=model(3,{e:F(1,2) for e in E})
    bad=H.gram({0});good=H.gram()
    assert psd(bad)[0] and det(bad)==0 and det(sub(bad,(0,1)))>0
    assert psd(good)[0] and det(good)>0
    assert force(3,{e:F(51,100) for e in E},(0,1,2))[0]==1
    assert force(3,{e:F(1,2) for e in E},(0,1,2)) is None
    H=model(3,{e:F(3,5) for e in E})
    assert H.one_phase_interval(0)==(F(5,27),F(1))
    assert model(3,{e:F(1,2) for e in E}).one_phase_interval(0)==(-1,1)
    H=model(7,{(0,1):F(1,4),(0,2):F(1,4),(1,2):F(1,2),
               (1,3):F(1,2),(1,4):F(1,2),(2,5):F(1,2),(2,6):F(1,2)})
    assert H.one_phase_interval(0)==(1,1)
    # Reuse exterior material: two isolated zero directions must cancel as powers of eps.
    H=model(5,{e:F(3,5) for e in E},diagonal=(1,1,1,0,0))
    assert H.one_phase_interval(0)==(F(5,27),F(1))
    # Connected equality in the extremal-eigenvalue monotonicity.
    H=model(6,{e:F(1,10) for e in E}|{(2,3):F(1,20),(3,4):F(1,10),
             (3,5):F(1,10),(4,5):F(4,5)})
    for badset in ({0},set()):
        M=H.gram(badset,shift=F(1,5))
        assert psd(M)[0] and det(M)==0
        assert not psd(H.gram(badset,shift=F(201,1000)))[0]
    # Theta restriction cannot be generalized to merely a cycle basis.
    def theta(signs):
        M=[[F(i==j) for j in range(5)] for i in range(5)]
        for k,(a,s) in enumerate(zip((F(1,4),F(3,5),F(3,5)),signs),2):
            M[0][k]=M[k][0]=a
            M[1][k]=M[k][1]=s*a
        return M
    assert psd(theta((1,1,-1)))[0] and not psd(theta((1,-1,-1)))[0]
    try: model(5,{(i,j):F(1,3) for i in (0,1) for j in (2,3,4)})
    except ValueError: pass
    else: raise AssertionError("unsupported topology accepted")

    rng=Random(920); nv=nd=0
    for k in range(90):
        n=1;E={}
        for _ in range(rng.randrange(1,5)):
            root=rng.randrange(n)
            length=rng.choice([1,3,3,4])
            vs=[root]+list(range(n,n+(length-1 if length>1 else 1)))
            n+=len(vs)-1
            es=list(zip(vs,vs[1:]))
            if length>1: es.append((vs[-1],root))
            for x,y in es:E[A['edge'](x,y)]=F(rng.randrange(1,15),20)
        model0=model(n,E,diagonal=[F(rng.randrange(10,29),20) for _ in range(n)])
        c=len(model0.cycles);R=model0.report()
        for bits in product((0,1),repeat=c):
            B={i for i,bit in enumerate(bits) if bit};M=model0.gram(B)
            ok,z=psd(M);nv+=1
            if z is not None: assert quo(z,M)<0
            assert not ok or R['any']
            for i in B:
                N=model0.gram(B-{i})
                assert not ok or psd(N)[0]
                C=set(v for e in model0.cycles[i] for v in e)
                W=F(4)
                for e in model0.cycles[i]:W*=E[e]
                for _ in range(6):
                    S=sorted({v for v in range(n) if rng.randrange(2)}|
                             (C if rng.randrange(2) else set()))
                    rhs=W*det(sub(M,[x for x in S if x not in C])) if C.issubset(S) else 0
                    assert det(sub(N,S))-det(sub(M,S))==rhs;nd+=1
    print(f"author cold: {nv} complete sign/PSD states, {nd} principal-minor flip identities")
    print("nonlocal force, nonjoint feasibility, phase interval incl. singular cases, connected equality, rank-cap and theta controls verified")

if __name__=="__main__": main()

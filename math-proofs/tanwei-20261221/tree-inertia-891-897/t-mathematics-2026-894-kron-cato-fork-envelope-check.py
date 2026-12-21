"""Cold replay #894 / A417. Same-directory A417 only."""
from fractions import Fraction as F
from math import sqrt
from itertools import combinations
from pathlib import Path
from runpy import run_path
from random import Random
T=run_path(str(Path(__file__).with_name("t-tool-2026-kron-cato-fork-envelope.py")))

def lin(A,B):
    n=len(A);R=[a+[b] for a,b in zip(A,B)]
    for j in range(n):
        k=next(i for i in range(j,n) if R[i][j])
        R[j],R[k]=R[k],R[j];p=R[j][j];R[j]=[r/p for r in R[j]]
        for i in range(n):
            if i!=j:
                t=R[i][j];R[i]=[x-t*y for x,y in zip(R[i],R[j])]
    return [r[-1] for r in R]

def check_trace():
    rng=Random(894)
    for _ in range(86):
        n=rng.randint(4,11)
        g=[(i,i+1,F(rng.randint(1,9),7)) for i in range(n-1)]
        g += [(i,j,F(rng.randint(1,17),9)) for i,j in combinations(range(n),2)
              if j>i+1 and rng.randrange(4)==0]
        B=sorted(rng.sample(list(range(n)),rng.randint(2,n-1)))
        I=sorted(set(range(n))-set(B)); order=I[:];rng.shuffle(order)
        K=T['kron'](n,g,B)
        assert T['kron'](n,g,B,order)==K
        L=[[F(0)]*n for i in range(n)]
        for i,j,c in g:
            L[i][i]+=c;L[j][j]+=c;L[i][j]-=c;L[j][i]-=c
        p={i:F(rng.randint(-9,11),5) for i in B}
        u=lin([[L[i][j] for j in I] for i in I],[-sum(L[i][j]*p[j] for j in B) for i in I])
        p.update(zip(I,u))
        assert sum(c*(p[i]-p[j])**2 for i,j,c in g)==sum(c*(p[i]-p[j])**2 for i,j,c in K)
    print("86 exact Schur / scalar-harmonic energy comparisons")

def lens_dist(d,s,q):
    y=sqrt(max(0.,s-d*d));a,b=0.,2*sqrt(q)-2
    f=lambda x:(x-d)**2+max(0.,y-sqrt(max(0.,4*q-(x+2)**2)))**2
    for _ in range(80):
        l=(2*a+b)/3;r=(a+2*b)/3
        if f(l)<f(r):b=r
        else:a=l
    return min(f(0),f(2*sqrt(q)-2),f((a+b)/2))

def fork():
    n=0
    for s in (F(0),F(1,2),F(1),F(7,2),F(4),F(6),F(9)):
      for d in (F(0),F(1,4),F(2,3),F(1),F(7,6),F(3,2),F(2)):
        if d*d>s:continue
        H=4+s+4*d;A,B=T['euclidean_tables'](s,H)
        assert T['covering_mix'](s,H,A) is not None and T['covering_mix'](s,H,B) is not None
        for k in range(9):
            p=F(k,8)
            C=tuple(tuple(p*x+(1-p)*y for x,y in zip(a,b)) for a,b in zip(A,B))
            assert T['covering_mix'](s,H,C) is not None
        lo,hi=T['fork_bracket'](s,H,37)
        assert T['fork_feasible'](s,H,hi)
        q=float((lo+hi)/2);q0=max(1.,q-1.e-7);q1=q+1.e-7
        if q>1+1.e-7:
            assert lens_dist(float(d),float(s),q0)>q0
        assert lens_dist(float(d),float(s),q1)<q1
        n+=1
    for L in (F(1,3),F(1,2),F(2),F(3)):
        for low,d in ((F(1,2),F(1,2)),(F(7,2),F(1,4)),(F(9),F(2))):
            high=4+low+4*d
            l,h=T['fork_bracket'](low,high,37,L)
            q=float((l+h)/2);r=float(L)
            Qp=q+1.e-7
            assert lens_dist(float(d),float(low),Qp)<Qp*r*r
            if q>1+1.e-7:
                Qm=q-1.e-7
                assert lens_dist(float(d),float(low),Qm)>Qm*r*r
            n+=1
    C=[[0,4,F(17,2),F(7,2)],[4,0,F(7,2),F(17,2)],
       [F(17,2),F(7,2),0,4],[F(7,2),F(17,2),4,0]]
    assert T['covering_mix'](F(7,2),F(17,2),C) is None
    g=F(1,6);S=(1-g)/4
    edges=[(0,4,S),(1,4,S),(2,5,S),(3,5,S),(4,5,g)]
    W,delta,I=T['trace_with_witness'](6,edges,range(4),[r+[0,0] for r in C]+[[0]*6]*2,4,[1,-1,1,-1])
    assert I==(0,1,2,3) and delta>0 and W==F(65,54) and W-delta>0
    q=(58-5*sqrt(55))/18; Wtrue=(32-8*sqrt(7))/9
    assert q < float(W) <= Wtrue
    print(n,"Euclidean envelopes, rational thresholds and independent lens checks")
    print("exact stress",W,"certified saving at this stress",delta,"true q",q,"naive W",Wtrue)

def star():
    a=[F(1)]*4+[F(1,5)]*2;w=[F(1,6)]*6
    C=[[(x+y)**2 if i!=j else 0 for j,y in enumerate(a)] for i,x in enumerate(a)]
    z=[F(1,4)]*4+[-F(1,2)]*2
    gain=T['star_defect'](w,C,z)
    cap=sum(w[i]*w[j]*C[i][j] for i,j in combinations(range(6),2))
    E=sum(x*y*y for x,y in zip(w,a))
    assert cap-E>=gain>0
    print("exact non-Hilbert metric tripod-star gap witness",gain)

def main():
    check_trace();fork();star()

if __name__=="__main__":main()

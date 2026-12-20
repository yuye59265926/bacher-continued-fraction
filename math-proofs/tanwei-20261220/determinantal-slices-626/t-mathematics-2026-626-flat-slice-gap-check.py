"""Author exact replay for #626/A149."""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb
from random import Random
from rank_two_slice_witness import rank_two_witness, slice_gap, partition_affinity_square

def det(A):
    A=[list(map(F,row)) for row in A];n=len(A);d=F(1)
    for i in range(n):
        j=next((q for q in range(i,n) if A[q][i]),None)
        if j is None:return F(0)
        if j!=i:A[i],A[j]=A[j],A[i];d=-d
        p=A[i][i];d*=p
        for j in range(i+1,n):
            r=A[j][i]/p
            if r:
                for l in range(i+1,n):A[j][l]-=r*A[i][l]
    return d

def null2(rows,k):
    A=[list(map(F,r)) for r in rows]; i=0;piv=[]
    for j in range(k):
        q=next((q for q in range(i,len(A)) if A[q][j]),None)
        if q is None:continue
        A[i],A[q]=A[q],A[i];s=A[i][j];A[i]=[v/s for v in A[i]]
        for q in range(len(A)):
            if q!=i and A[q][j]:
                p=A[q][j];A[q]=[a-p*b for a,b in zip(A[q],A[i])]
        piv.append(j);i+=1
    if i!=k-2:return None
    basis=[]
    for j in range(k):
        if j not in piv:
            v=[F(l==j) for l in range(k)]
            for q,p in enumerate(piv):v[p]=-A[q][j]
            basis.append(v)
    return basis

def full_fibre_replay(X,k):
    n=len(X);sets=tuple(combinations(range(n),k));raw={}
    for I in sets:raw[I]=det([X[i] for i in I])**2
    mass=sum(raw.values()); Q=F(1,len(sets))
    S_eval={}
    for S in combinations(range(n),k-2):
        left=tuple(i for i in range(n) if i not in S)
        R=null2([X[i] for i in S],k)
        if R is None:
            Y=[(1,0),(0,1)]+[(1,0)]*(len(left)-2)
        else:
            Y=[tuple(sum(x*y for x,y in zip(X[i],r)) for r in R) for i in left]
        w=rank_two_witness(Y,real=True)["witness"]
        S_eval[S]={tuple(left[a] for a in p):z for p,z in w.items()}
    E1=E0=F(0)
    for I,t in raw.items():
        z=sum(S_eval[S][tuple(i for i in I if i not in S)]
              for S in combinations(I,k-2))/comb(k,2)
        E1+=t*z/mass;E0+=Q*z
    tv=sum(abs(t/mass-Q) for t in raw.values())/2
    assert E1<=F(1,4) and E0-E1>=slice_gap(n,k,True)
    assert tv>=E0-E1
    return len(S_eval)

def axes(reps,real):
    X=[(1,0),(0,1),(1,1),(1,-1)]
    s=[1,1,F(1,2),F(1,2)]
    if not real:X += [(1,(0,1)),(1,(0,-1))];s += [F(1,2)]*2
    return X*reps,s*reps

def main():
    for real in (True,False):
        d=2 if real else 3
        for r in (1,2,3,6,10):
            X,s=axes(r,real);n=len(X)
            data=rank_two_witness(X,real,row_scale_square=s)
            assert data["actual_tv"]==F(n-2,2*d*(n-1))
            assert data["expectation_projection"]==F(d-1,2*d)
            assert data["expectation_uniform"]==F(n-2,2*(n-1))
    rng=Random(626);count=0
    for n,k in ((8,2),(8,3),(10,4),(11,5)):
        for _ in range(3):
            while True:
                X=[[rng.randrange(-4,5) if i else 0 for j in range(k)] for i in range(n)]
                if det(X[1:k+1]):break
            count+=full_fibre_replay(X,k)
    # Well-concentrated variable-count DPPs: exact spectral mixture witness.
    S=(0,1);n=8;W=[[(-1)**((i&j).bit_count()) for j in range(n)] for i in range(n)]
    pairs=list(combinations(range(n),2))
    test=rank_two_witness([[W[i][j] for j in S] for i in range(n)],True)["witness"]
    for e in (F(1,100),F(1,50),F(1,30)):
        p=[1-e if j in S else e for j in range(n)];mass=Ep=F(0)
        for J in pairs:
            w=F(1)
            for j in range(n):w*=p[j] if j in J else 1-p[j]
            mass+=w
            Ep+=w*sum(F(det([[W[i][j] for j in J] for i in I])**2,n*n)*f
                        for I,f in test.items())
        assert mass>F(3,4) and Ep<=F(1,4)
    # Direct unitary-compound application for rank 2 and a central rank.
    comp_entries=0
    for k in (2,4):
        sets=tuple(combinations(range(n),k));B=len(sets);marg=[F(0)]*B;tv=F(0)
        for J in sets:
            s=F(0)
            for i,I in enumerate(sets):
                v=F(det([[W[i][j] for j in J] for i in I])**2,n**k)
                marg[i]+=v;s+=v;tv+=abs(v-F(1,B))
            assert s==1
        assert marg==[1]*B and tv/(2*B)>=slice_gap(n,k,True)
        comp_entries+=B*B
    same=partition_affinity_square([(100,50)]*10)
    assert F(0)<same<1 and same==(1-slice_gap(100,50)**2)**10
    assert partition_affinity_square([(4,2),(10,1)])==1
    print("10 exact repeated-axis sharp examples;",count,"Palm fibres")
    print("3 spectral mixtures;",comp_entries,"unitary-compound entries; exact partition affinity checks")

if __name__=="__main__":main()

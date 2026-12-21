"""Author cold replay for #928; depends only on same-directory A451."""
from fractions import Fraction as F
from collections import defaultdict
from itertools import permutations,product
from pathlib import Path
from random import Random
import runpy

NAME="t-tool-2026-cyclic-monotone-coupling-shortest-path.py"

def law(C):
    a=defaultdict(F)
    for x,p in C:a[x]+=p
    return dict(a)

def main():
    S=runpy.run_path(str(Path(__file__).with_name(NAME)))
    solve=S['cyclic_monotone']
    D=[[(0,F(3,4)),(1,F(1,4))],[(0,F(1,4)),(1,F(3,4))]]
    A=[(0,1,None),(1,0,None)]
    R=solve(D,A)
    assert R['mass']==F(1,2) and all(x[0]==x[1] for x,p in R['success_atoms'])
    # No universal walk bound in terms of number of vertices.
    n=40
    E=[(i,F(1,n)) for i in range(n)]
    R=solve([E,E],[(0,1,tuple(range(1,n+1))),(1,0,None)])
    assert R['mass']==0
    assert sum(u==0 and v==1 for u,v in zip(R['walk'],R['walk'][1:]))>=n
    # One self-arrow monotone, and another which is not allowed.
    assert solve([[(0,1)]],[(0,0,(1,))])['mass']==0
    try:solve([E,E],[(0,1,tuple(range(n,0,-1)))])
    except ValueError:pass
    else:raise AssertionError("nonmonotone input accepted")

    r=Random(928);nc=nt=0
    for rep in range(170):
        k=r.randrange(1,6)
        X=[tuple(r.randrange(3) for s in range(3)) for i in range(k)]
        C=[[(v,F(1,3)) for v in x] for x in X];support=[sorted(set(x)) for x in X]
        A=[(i,j,tuple(sorted(r.randrange(-1,4) for x in support[i])))
           for i in range(k) for j in range(k) if r.randrange(3)==0]
        G={(i,j):dict(zip(support[i],a)) for i,j,a in A}
        R=solve(C,A);p=R['mass'];d=R['cdf']
        def good(x):
            return all(x[j]>=g[x[i]] for (i,j),g in G.items())
        for i in range(k):
            assert law((x[i],q) for x,q in R['atoms'])==law(C[i])
        assert sum(q for x,q in R['atoms'] if good(x))==p
        P=[tuple(set(permutations(x))) for x in X[1:]]
        m=max(sum(good(x) for x in zip(X[0],*Y)) for Y in product(*P))
        assert F(m,3)==p
        # Independently verify any reported cut is a telescoping chain of
        # valid inequalities, not just a collection of tight weights.
        P=R['threshold_path'];left=None
        for a,b,w,t,info in P:
            assert a==left;left=b
            if t=='mass':
                i,j=info
                assert a==((i,j-1) if j else None) and b==(i,j)
                assert w==law(C[i])[support[i][j]]
            elif t=='reverse':
                i,j=info
                assert a==(i,j) and b==((i,j-1) if j else None) and w==0
            else:
                i,j,m0,m1=info
                pre=[h for h,v in enumerate(support[i]) if G[i,j][v]<=support[j][m1]]
                assert m0==max(pre,default=-1)
                assert a==((i,m0) if m0>=0 else None) and b==(j,m1) and w==0
            nt+=1
        i,j=left
        assert j==len(support[i])-1 and p==sum(a[2] for a in P)
        # Treat repeated vertices as separate copies and solve the witnessed
        # finite chain independently by the scalar greedy scan.
        w0=R['walk'];H=[q for v,q in sorted(law(C[w0[0]]).items())]
        for i in range(1,len(H)):H[i]+=H[i-1]
        for u,v in zip(w0,w0[1:]):
            old=F(0);Z=[]
            for x,a in sorted(law(C[v]).items()):
                s=[i for i,y in enumerate(support[u]) if G[u,v][y]<=x]
                old=min(old+a,H[s[-1]] if s else 0);Z.append(old)
            H=Z
        assert H[-1]==p
        nc+=1
    print(f"author cold: {nc} cyclic/acyclic tests, {nt} independent threshold inequalities")
    print("true primal vs integer enumeration and witnessed copies; arbitrary-length drift, overlap and self-loop verified")

if __name__=='__main__':main()

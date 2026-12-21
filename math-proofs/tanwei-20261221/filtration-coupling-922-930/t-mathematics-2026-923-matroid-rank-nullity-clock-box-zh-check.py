"""#923 author cold replay; A446 in the same directory."""
from fractions import Fraction as F
from itertools import combinations,product
from pathlib import Path
from random import Random
import runpy

NAME="t-tool-2026-matroid-rank-nullity-clock-box.py"

def rank_vec(C,S):
    a=[list(map(F,C[i])) for i in S]
    if not a:return 0
    k=0
    for j in range(len(a[0])):
        r=next((r for r in range(k,len(a)) if a[r][j]),None)
        if r is None:continue
        a[r],a[k]=a[k],a[r]
        for i in range(k+1,len(a)):
            d=a[i][j]/a[k][j]
            for h in range(j,len(a[0])):a[i][h]-=d*a[k][h]
        k+=1
        if k==len(a):break
    return k

def rank_graph(n,E,S):
    N=[set() for _ in range(n)]
    for i in S:
        x,y=E[i];N[x].add(y);N[y].add(x)
    used=set();k=0
    for x in range(n):
        if x in used:continue
        k+=1;q=[x];used.add(x)
        for y in q:
            for z in N[y]-used:
                used.add(z);q.append(z)
    return n-k

def main():
    A=runpy.run_path(str(Path(__file__).with_name(NAME)))
    G,V=A['graph_schedule'],A['column_schedule']
    e=[(0,1),(1,2),(0,2)]
    q=G(3,e,(0,0,1),(4,5,1),vertex_times=(0,0,0))
    assert q['basis']==(0,1) and not q['common'] and q['area']==4
    assert q['profiles']==((0,2,0,0,0),(1,2,0,1,1),(4,2,0,1,1),(5,2,1,1,0))
    q=G(3,e,(0,0,1),(4,5,1),vertex_times=(2,2,2))
    assert q['common'] and q['area']==0 and q['raw_gates']!=(0,0,1)
    # Four oriented triangular facets of a tetrahedron, no 3-cell.
    E=list(combinations(range(4),2)); C=[]
    for i,j,k in combinations(range(4),3):
        S={(j,k):1,(i,k):-1,(i,j):1}
        C.append([S.get(e,0) for e in E])
    q=V(C,(0,0,0,1),(4,5,6,1))
    assert q['area']==5 and not q['common']
    assert q['profiles'][1]==(1,3,0,1,1)
    rng=Random(923); nq=nb=nx=0
    for z in range(130):
        n=rng.randrange(2,5)
        L=[]
        if z%2:
            E=list(e for e in combinations(range(n),2) if rng.randrange(4))
            k=len(E);rank=lambda S:rank_graph(n,E,S)
            f=lambda L,U:G(n,E,L,U)
        else:
            k=rng.randrange(1,7)
            C=[[rng.randrange(-1,2) for _ in range(n)] for j in range(k)]
            rank=lambda S:rank_vec(C,S)
            f=lambda L,U:V(C,L,U)
        L=[rng.randrange(4)-2 for _ in range(k)];U=[t+rng.randrange(3) for t in L]
        q=f(L,U);T=set(q['basis']);r=rank(range(k))
        allbases=[set(B) for B in combinations(range(k),r) if rank(B)==r]
        lmin=min(sum(L[i] for i in B) for B in allbases)
        umin=min(sum(U[i] for i in B) for B in allbases)
        lbest=[B for B in allbases if sum(L[i] for i in B)==lmin]
        nb+=len(allbases)
        assert T in lbest
        assert q['common']==any(sum(U[i] for i in B)==umin for B in lbest)
        assert q['area']==min(sum(U[i] for i in B) for B in lbest)-umin
        eligible=[]
        for x in product(*(range(l,u+1) for l,u in zip(L,U))):
            Filt=[[i for i,t0 in enumerate(x) if t0<=t] for t in sorted(set(L+U))]
            if all(rank(S)==row[1] for S,row in zip(Filt,q['profiles'])):
                eligible.append([len(S)-rank(S) for S in Filt]);nx+=1
        for j,(t,r,u,h,d) in enumerate(q['profiles']):
            B={i for i in range(k) if U[i]<=t}
            assert h==min(x[j] for x in eligible)
            assert d==rank(B)-max(len(B&Q) for Q in lbest)
        nq+=1
    print(f"author cold: {nq} graph/column matroids, {nb} exhaustive bases, {nx} rank-optimal clock tables")
    print("fixed vertex gates; genuine 2-dimensional boundary; strict no-common-basis examples verified")

if __name__=="__main__":main()

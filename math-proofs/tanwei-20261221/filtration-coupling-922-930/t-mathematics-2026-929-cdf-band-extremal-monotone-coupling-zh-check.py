"""Cold author check for #929; same-directory A452, no external deps."""
from fractions import Fraction as F
from itertools import product,permutations
from collections import defaultdict
from pathlib import Path
from random import Random
import runpy

NAME="t-tool-2026-cdf-band-extremal-monotone-coupling.py"

def main():
    A=runpy.run_path(str(Path(__file__).with_name(NAME)))['Bands']
    Q=[((0,1),(0,1),(1,1)),((0,1),(F(1,2),1),(F(1,2),1))]
    eq=A(Q,[(0,1,None),(1,0,None)])
    assert eq.optimistic()['mass']==1
    # With A flexible and B uniform, actual worst equality mass is 1/2.
    assert all(A([(Q[0][0],C,C),Q[1]],[(0,1,None),(1,0,None)])
               .optimistic()['mass']==F(1,2) for C in ((0,1),(1,1)))
    try:eq.pessimistic()
    except ValueError:pass
    else:raise AssertionError("pessimistic must reject a directed cycle")
    D=A(Q,[(0,1,None)])
    assert D.optimistic()['mass']==1 and D.pessimistic()['mass']==F(1,2)
    r=Random(929);nb=nv=nd=0
    for case in range(130):
        n=r.randrange(2,5);z=(0,1,2);bands=[]
        for i in range(n):
            A0=sorted(r.randrange(3) for _ in range(2));A1=sorted(r.randrange(3) for _ in range(2))
            l=[];u=[]
            for t in z:
                a,b=F(sum(x<=t for x in A0),2),F(sum(x<=t for x in A1),2)
                l.append(min(a,b));u.append(max(a,b))
            bands.append((z,tuple(l),tuple(u)))
        P=[(i,j) for i in range(n) for j in range(n) if (i<j or case%2) and r.randrange(3)==0]
        arcs=[(i,j,tuple(sorted(r.randrange(-1,4) for _ in z))) for i,j in P]
        gg={(i,j):f for i,j,f in arcs}
        def good(x):return all(x[j]>=f[int(x[i])] for (i,j),f in gg.items())
        B=A(bands,arcs)
        sub=[]
        for _,l,u in bands:
            C=[]
            for a,b in product(z,repeat=2):
                if a<=b and all(s<=F((a<=t)+(b<=t),2)<=h for t,s,h in zip(z,l,u)):
                    C.append((a,b))
            sub.append(C)
        R=[]
        for L in product(*sub):
            V=[tuple(set(permutations(p))) for p in L[1:]]
            C=max(sum(good(row) for row in zip(L[0],*v)) for v in product(*V))
            R.append(F(C,2));nv+=1
        out=[(B.optimistic(),max(R))]
        if not case%2:out.append((B.pessimistic(),min(R)));nd+=1
        for S,p in out:
            assert S['mass']==p and sum(w for x,w in S['atoms'] if good(x))==p
            for i,(Z,l,u) in enumerate(bands):
                data=defaultdict(F)
                for x,w in S['atoms']:data[x[i]]+=w
                Fout=tuple(sum(w for x,w in data.items() if x<=t) for t in Z)
                assert tuple(S['selected_cdfs'][i])==Fout
                assert all(a<=b<=c for a,b,c in zip(l,Fout,u))
            assert p==sum(w for a,b,w,k in S['cut'])
        nb+=1
    print(f"author cold: {nb} CDF-band graphs, {nd} DAG endpoint pairs, {nv} exact marginal-case enumerations")
    print("verified full primal atoms and exact certificates; cyclic optimistic, cyclic pessimistic refusal")

if __name__=='__main__':main()

"""Cold check for #927; standard library + same-directory A450."""
from fractions import Fraction as F
from collections import defaultdict
from itertools import product,permutations
from pathlib import Path
from random import Random
import runpy

NAME="t-tool-2026-monotone-dag-worst-path-coupling.py"

def measure(C):
    d=defaultdict(F)
    for v,p in C:d[v]+=p
    return dict(d)

def main():
    S=runpy.run_path(str(Path(__file__).with_name(NAME)))
    solve=S['monotone_dag']
    C=[[(1,1)],[(0,F(1,2)),(2,F(1,2))],[(1,1)]]
    assert solve(C,[(0,1,None)])['mass']==F(1,2)
    assert solve(C,[(1,2,None)])['mass']==F(1,2)
    assert solve(C,[(0,1,None),(1,2,None)])['mass']==0
    # Each path can be perfect without any perfect joint law if a
    # nonmonotone reversal edge is accepted (the API must reject it).
    U=[[(0,F(1,2)),(1,F(1,2))]]*4
    try:solve(U,[(0,1,None),(0,2,None),(1,3,None),(2,3,(1,0))])
    except ValueError:pass
    else:raise AssertionError("nonmonotone map accepted")
    try:solve(U,[(0,1,None),(1,0,None)])
    except ValueError:pass
    else:raise AssertionError("cycle accepted")

    r=Random(927);ns=nt=0
    for rep in range(140):
        n=r.randrange(2,6)
        X=[tuple(r.randrange(3) for i in range(3)) for j in range(n)]
        Ds=[[(v,F(1,3)) for v in row] for row in X]
        supports=[sorted(set(row)) for row in X]
        A=[]
        for i in range(n):
            for j in range(i+1,n):
                if r.randrange(3):
                    img=tuple(sorted(r.randrange(-1,4) for v in supports[i]))
                    A.append((i,j,img))
        G={(i,j):dict(zip(supports[i],img)) for i,j,img in A}
        def ok(x,arcs=G):
            return all(x[j]>=g[x[i]] for (i,j),g in arcs.items())
        R=solve(Ds,A);p=R['mass'];C=R['tight_slabs']
        # Independently verify the slab cover on EVERY support tuple, and
        # primal coupling marginal identities, all without optimizing flows.
        for x in product(*supports):
            if ok(x):
                assert any(lo<supports[i].index(x[i])<=hi for i,lo,hi in C)
            nt+=1
        for i in range(n):
            assert measure((x[i],a) for x,a in R['atoms'])==measure(Ds[i])
        assert sum(a for x,a in R['atoms'] if ok(x))==p
        P=[tuple(set(permutations(row))) for row in X[1:]]
        best=max(sum(ok(x) for x in zip(X[0],*rows)) for rows in product(*P))
        assert p==F(best,3)
        seq=[i for i,a,b in C]
        patharcs=[(i,j,img) for i,j,img in A if (i,j) in set(zip(seq,seq[1:]))]
        assert len(patharcs)==len(seq)-1 and solve(Ds,patharcs)['mass']==p
        ns+=1
    print(f"author cold: {ns} monotone DAGs, {nt} full-support tuples by independent slab audit")
    print("all DAGs checked against integer coupling enumeration; exact primal and tight path; nonmonotone/cyclic refusal")

if __name__=="__main__":main()

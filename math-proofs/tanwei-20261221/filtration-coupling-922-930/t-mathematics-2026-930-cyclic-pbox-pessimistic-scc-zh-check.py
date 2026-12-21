"""Cold replay for #930; same-directory A453 and A452 required."""
from fractions import Fraction as F
from itertools import permutations,product
from pathlib import Path
from random import Random
import runpy

NAME="t-tool-2026-cyclic-pbox-pessimistic-scc.py"

def test_path(R,B):
    last=None;seen=set();total=F(0)
    for rec in R['threshold_path']:
        if rec[0]=='arrow':
            _,u,a,v,b=rec
            assert last==((u,a) if a>=0 else None)
            f=B.M[u,v];z=B.Z[v][b]
            assert a==max((j for j,x in enumerate(f) if x<=z),default=-1)
            X=[(v,b)]
        else:
            op,v,a,b=rec
            assert last==((v,a) if a>=0 else None)
            if op=='run':
                X=[(v,k) for k in range(a+1,b+1)]
                total+=max(0,B.L[v][b]-(B.U[v][a] if a>=0 else 0))
            else:X=[(v,k) for k in range(a-1,b-1,-1)]
        for x in X:
            assert x not in seen;seen.add(x)
        last=X[-1]
    assert last[1]==len(B.Z[last[0]])-1 and total==R['mass']

def main():
    C=runpy.run_path(str(Path(__file__).with_name(NAME)))['CyclicPessimistic']
    Q=[((0,1),(0,1),(1,1)),((0,1),(F(1,2),1),(F(1,2),1))]
    g=C(Q,[(0,1,None),(1,0,None)])
    q=g.solve()
    assert q['mass']==g.equality()['mass']==F(1,2)
    test_path(q,g.B)
    try:g.solve(max_scc=3)
    except ValueError:pass
    else:raise AssertionError("missing state-cap guard")
    t=C([((0,1,2,3),(0,F(1,4),F(1,2),1),(F(1,2),F(1,2),1,1))]*3,
        [(0,1,None),(1,2,None),(2,0,None)])
    assert t.solve(max_scc=12)['mass']==t.equality()['mass']
    r=Random(930);cases=choices=cyclic=limit=0
    for trial in range(110):
        n=r.randrange(1,5);z=(0,1,2);bands=[]
        for i in range(n):
            a=[r.randrange(3) for _ in range(2)];b=[r.randrange(3) for _ in range(2)]
            L=[];U=[]
            for c in z:
                x,y=F(sum(k<=c for k in a),2),F(sum(k<=c for k in b),2)
                L.append(min(x,y));U.append(max(x,y))
            bands.append((z,tuple(L),tuple(U)))
        if trial%11==0:
            A=[(i,(i+1)%n,None) for i in range(n)]
        else:A=[(i,j,tuple(sorted(r.randrange(-1,4) for k in z)))
                for i in range(n) for j in range(n) if r.randrange(3)==0]
        g=C(bands,A);R=g.solve();test_path(R,g.B)
        limit=max(limit,max(R['cyclic_sizes'],default=0))
        cyclic+=bool(R['cyclic_sizes'])
        D=[]
        for Z,L,U in bands:
            D.append([x for x in product(Z,repeat=2) if x[0]<=x[1] and
                      all(a<=F(sum(v<=t for v in x),2)<=b for t,a,b in zip(Z,L,U))])
        def good(x):
            return all(x[j]>=f[int(x[i])] for (i,j),f in g.B.M.items())
        vals=[]
        for Ms in product(*D):
            P=[set(permutations(x)) for x in Ms[1:]]
            vals.append(F(max(sum(good(x) for x in zip(Ms[0],*vals))
                              for vals in product(*P)),2));choices+=1
        assert min(vals)==R['mass']
        assert sum(p for x,p in R['atoms'] if good(x))==R['mass']
        if trial%11==0:
            assert g.equality()['mass']==R['mass']
        cases+=1
    print(f"author cold: {cases} boxes incl. {cyclic} cyclic SCC instances, {choices} marginal choices, r_max={limit}")
    print("verified simple physical threshold paths, true couplings and the polynomial identity specialization")

if __name__=='__main__':main()

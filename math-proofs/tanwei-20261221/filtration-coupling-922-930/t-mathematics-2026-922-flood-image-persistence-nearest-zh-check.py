"""Author cold replay for #922, with A445 in same directory."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from random import Random
import runpy

NAME="t-tool-2026-flood-image-persistence-nearest.py"

def components(G,x,t):
    n=G.n; free={i for i,v in enumerate(x[:n]) if v<=t}
    label={}
    for k in sorted(free):
        if k in label:continue
        label[k]=k;q=[k]
        for u in q:
            for v,e in G.adj[u]:
                if v in free and x[e]<=t and v not in label:
                    label[v]=k;q.append(v)
    return label

def rank(G,x,s,t):
    B=components(G,x,t)
    return len({B[v] for v in range(G.n) if x[v]<=s})

def connected_match(I,J):
    sentinel=F(10**7)
    H=[[k for k,(c,d) in enumerate(J) if c<=a and
        (b if b is not None else sentinel)<=(d if d is not None else sentinel)]
       for a,b in I]
    def rec(i,free):
        return i==len(I) or any(rec(i+1,free-{j}) for j in H[i] if j in free)
    return rec(0,set(range(len(J))))

def main():
    A=runpy.run_path(str(Path(__file__).with_name(NAME)))
    G=A['FloodGraph']
    path=G(3,[(0,1),(1,2)])
    assert path.flood((0,0,0,0,0),(0,4,4,0,0))==(0,0,0,0,0)
    e,x,_=path.nearest_minimal((0,0,0,0,0),(0,4,4,0,0),(0,4,0,0,0))
    assert (e,x)==(2,(0,2,2,0,0))
    gate=G(2,[(0,1)])
    e,x,_=gate.nearest_minimal((0,0,0),(0,4,4),(0,0,4),(1,2,1))
    assert (e,x)==(F(4,3),(0,F(8,3),F(8,3)))
    star=G(5,[(0,1),(0,2),(0,3),(0,4)])
    # Departing no physical upper-gate condition: all fixed gates available.
    def twosides(h):
        v=(h,0,0,1,1)
        return rank(star,v+(0,)*4,0,0),rank(star,tuple(-a for a in v)+(-1,)*4,-1,-1)
    assert [twosides(h) for h in (0,F(1,2),1)]==[(1,2),(2,2),(2,1)]
    # H1 obstruction: at height 0 maintaining a connected H0 requires all
    # 6 vertices and all 6 fixed edges, hence a cycle.
    cycle=G(6,[(0,1),(1,2),(2,0),(0,3),(1,4),(2,5)])
    L=(0,)*12;U=(1,1,1,0,0,0)+(0,)*6
    z=cycle.flood(L,U)
    assert rank(cycle,z,0,0)==1 and rank(cycle,U,0,0)==3
    assert sum(max(z[i],z[j],z[k])<=0 for k,(i,j) in enumerate(cycle.E,6))==6
    assert sum(max(U[i],U[j],U[k])<=0 for k,(i,j) in enumerate(cycle.E,6))==0
    rng=Random(922);nr=nm=nn=0
    for a in range(65):
        n=rng.randrange(2,5)
        edges=[(i,j) for i in range(n) for j in range(i+1,n) if rng.randrange(3)]
        graph=G(n,edges)
        lo=tuple(rng.randrange(3)-1 for _ in range(graph.N))
        up=tuple(v+rng.randrange(2) for v in lo)
        z=graph.flood(lo,up)
        bt=graph.barcode(z)
        for s in range(-1,3):
            for t in range(s,3):
                lab=components(graph,lo,t)
                truth=len({lab[i] for i in range(n) if up[i]<=s})
                assert rank(graph,z,s,t)==truth
                assert sum(b<=s and (d is None or t<d) for b,d in bt)==truth
                nr+=1
        for x in product(*(range(a,b+1) for a,b in zip(lo,up))):
            assert connected_match(bt,graph.barcode(x))
            if graph.beta_events(x)==graph.beta_events(z): assert graph.barcode(x)==bt
            nm+=1
        yy=tuple(rng.randrange(-2,4) for _ in lo)
        opt,res,_=graph.nearest_minimal(lo,up,yy)
        assert graph.barcode(res)==bt
        assert max(abs(x-y) for x,y in zip(res,yy))==opt
        grid=[[F(x,2) for x in range(2*a,2*b+1)] for a,b in zip(lo,up)]
        if graph.N<=6:
            assert opt==min(max(abs(x-y) for x,y in zip(res,yy)) for res in product(*grid)
                           if graph.barcode(res)==bt)
            nn+=1
    print(f"author cold: {nr} independent image-rank/BFS checks, {nm} containment matches, {nn} independent nearest half-grid optima")
    print("true gated rational crossing 4/3, positive half-range optimum, H1 incompatibility verified")

if __name__=="__main__":main()

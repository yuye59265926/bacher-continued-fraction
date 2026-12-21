"""Author cold replay; uses only A448 in same directory and stdlib."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from random import Random
import runpy

NAME="t-tool-2026-cactus-synchronous-latest-cycles.py"

def components(n,E,x,t):
    good={i for i in range(n) if x[i]<=t}
    N=[[] for i in range(n)]
    for i,(u,v) in enumerate(E,n):
        if x[i]<=t and u in good and v in good:
            N[u].append(v);N[v].append(u)
    lab={}
    for i in good:
        if i in lab:continue
        lab[i]=i;Q=[i]
        for u in Q:
            for v in N[u]:
                if v not in lab:lab[v]=i;Q.append(v)
    return lab

def level_targets(n,E,L,U,grid):
    Q=[]
    for t in grid:
        A=components(n,E,L,t)
        Q.append(len({A[v] for v in range(n) if U[v]<=t}))
    return Q

def h0_opt(n,E,x,grid,tar):
    return all(len(set(components(n,E,x,t).values()))==d for t,d in zip(grid,tar))

def holds(n,E,L,U,H,grid):
    for t in grid:
        A,B=components(n,E,L,t),components(n,E,H,t)
        D={}
        for i in range(n):
            if U[i]<=t:
                if A[i] in D and D[A[i]]!=B[i]:return False
                D[A[i]]=B[i]
    return True

def main():
    A=runpy.run_path(str(Path(__file__).with_name(NAME)))
    G=A['CactusClock']
    # Unrepaired nominations 0 and 3 cut both gaps of the square.
    E=[(1,0),(0,2),(2,3),(3,1),(0,4),(4,5),(5,0)]
    n=6;g=G(n,E);L=(0,)*13;U=(1,0,0,2,1,1)+(0,)*7
    R=g.latest(L,U)
    assert sorted(R['births'].values())==[1,2]
    assert len(R['replacements'])==1 and R['replacements'][0][1:]==(0,4,1)
    H=list(L);H[0]=1;H[3]=2
    assert not holds(n,E,L,U,H,range(3))
    assert holds(n,E,L,U,R['holds'],range(3))
    assert h0_opt(n,E,R['clocks'],range(3),level_targets(n,E,L,U,range(3)))
    # A simple diamond fails coordinatewise cycle-birth amalgamation.
    E=[(0,1),(0,2),(1,2),(1,3),(2,3)]
    n=4;L=(0,0,0,1,0,0,0,1,1);U=(0,0,0,1,0,2,2,1,1)
    C=((1,2,3,6,7,8),(0,1,2,3,4,5,7,8),(0,1,2,4,5,6))
    tar=level_targets(n,E,L,U,range(3))
    V={tuple(max(x[i] for i in c) for c in C)
       for x in product(*(range(a,b+1) for a,b in zip(L,U))) if h0_opt(n,E,x,range(3),tar)}
    assert tuple(map(max,zip(*V)))==(2,2,2) and (2,2,2) not in V
    try:G(4,E)
    except ValueError:pass
    else:raise AssertionError("diamond should be refused")
    # Exact nonzero penalty, with genuinely non-integer original endpoints.
    E=[(0,1),(1,2),(2,0),(0,3),(1,4),(2,5)]
    g=G(6,E);h=F(1,2)
    R=g.latest((0,0,0,h,h,h)+(0,)*6,(1,1,1,h,h,h)+(0,)*6)
    assert R['early']==h and tuple(R['births'].values())==(h,)

    r=Random(925);ng=nx=nc=0
    for k in range(210):
        E=[];n=1
        for _ in range(r.randrange(1,6)):
            j=r.choice([1,1,2,3])
            V=[r.randrange(n)]+list(range(n,n+j));n+=j
            E.extend(zip(V,V[1:]))
            if j>1:E.append((V[-1],V[0]))
        if r.randrange(3)==0:n+=1
        g=G(n,E); L=[r.randrange(-1,3) for i in range(g.N)]
        moving=set(r.sample(range(g.N),r.randrange(min(g.N,8)+1)))
        U=[a+r.randrange(1,3) if i in moving else a for i,a in enumerate(L)]
        grid=range(min(L),max(U)+1);tar=level_targets(n,E,L,U,grid)
        R=g.latest(L,U)
        assert h0_opt(n,E,R['clocks'],grid,tar)
        for i in range(g.N):
            h=list(L)
            for z in range(L[i],U[i]+1):
                h[i]=z;nc+=1
                assert holds(n,E,L,U,h,grid)==(z<=R['coordinate_caps'][i])
        if k<125:
            C=[(i,S) for i,S in enumerate(g.sequence) if len(g.blocks[i])>1]
            maxima=dict((i,min(L)) for i,S in C)
            for x in product(*(range(a,b+1) for a,b in zip(L,U))):
                nx+=1
                if h0_opt(n,E,x,grid,tar):
                    for i,S in C:maxima[i]=max(maxima[i],max(x[s] for s in S))
            assert maxima==R['births']
        ng+=1
    print(f"author cold: {ng} cacti, {nc} coordinate holds/BFS, {nx} full clock tables")
    print("repair genuinely needed, common latest synthesis, diamond nonextension and exact half-loss verified")

if __name__=="__main__": main()

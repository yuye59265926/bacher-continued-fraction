"""Author cold replay for #924; requires A447 in the same directory."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from random import Random
import runpy

NAME="t-tool-2026-cactus-joint-h0-h1-clock-box.py"

def comp(n,E,x,t):
    avail={i for i in range(n) if x[i]<=t};ans={};num=0
    N=[[] for _ in range(n)];m=0
    for i,(a,b) in enumerate(E,n):
        if a in avail and b in avail and x[i]<=t:
            m+=1;N[a].append(b);N[b].append(a)
    for v in avail:
        if v in ans:continue
        q=[v];ans[v]=num
        for a in q:
            for b in N[a]:
                if b not in ans:ans[b]=num;q.append(b)
        num+=1
    return ans,num,m-len(avail)+num

def judge(n,E,L,U,x,levels,only_h0=False):
    for t in levels:
        A,_,_=comp(n,E,L,t)
        X,p,q=comp(n,E,x,t)
        _,_,baseline=comp(n,E,U,t)
        lo=len({A[v] for v in range(n) if U[v]<=t})
        if p!=lo or (q!=baseline and not only_h0):return False
    return True

def preserve_connections(n,E,L,U,Lt,levels):
    for t in levels:
        A,_,_=comp(n,E,L,t);B,_,_=comp(n,E,Lt,t)
        D={}
        for v in range(n):
            if U[v]<=t:
                assert v in A and v in B
                if A[v] in D and D[A[v]]!=B[v]:return False
                D[A[v]]=B[v]
    return True

def main():
    A=runpy.run_path(str(Path(__file__).with_name(NAME)))
    G=A['CactusClock']
    n=4;E=[(0,1),(1,2),(2,3),(3,0)]
    g=G(n,E);L=(0,)*8;U=(0,1,0,1)+(0,)*4
    C=g.constraints(L,U)[0]
    assert (1,3) in C[1] and C[2]=={1,3}
    x=g.both(L,U);assert x is not None and judge(n,E,L,U,x['clocks'],(0,1))
    g=G(6,[(0,1),(1,2),(0,2),(0,3),(1,4),(2,5)])
    assert g.both((0,)*12,(1,1,1)+(0,)*9) is None
    lam,X,_=g.min_early((0,0,0,F(1,2),F(1,2),F(1,2))+(0,)*6,
                        (1,1,1,F(1,2),F(1,2),F(1,2))+(0,)*6)
    assert lam==F(1,2) and list(X["births"].values())==[F(1,2)]
    # Edge clocks genuinely participate in the positive clause.
    g=G(3,[(0,1),(1,2),(0,2)])
    x=g.both((0,0,0,0,0,0),(0,0,0,1,1,1))
    assert x is not None and len(x["held"])==1
    assert judge(3,g.E,(0,)*6,(0,0,0,1,1,1),x['clocks'],(0,1))
    try:G(4,[(0,1),(1,2),(2,0),(0,3),(3,2)])
    except ValueError:pass
    else:raise AssertionError("overlapping cycles incorrectly accepted")

    rng=Random(924);nc=nr=flags=earlyct=0
    for z in range(175):
        n=1;E=[]
        for k in range(rng.randrange(1,5)):
            root=rng.randrange(n)
            size=rng.choice((1,1,2,3))
            V=[root]+list(range(n,n+size));n+=size
            E+=list(zip(V,V[1:]))
            if size>1:E.append((V[-1],root))
        if rng.randrange(3)==0:n+=1
        g=G(n,E);size=g.N
        l=tuple(rng.randrange(-1,3) for i in range(size))
        move=set(rng.sample(range(size),rng.randrange(0,min(size,8)+1)))
        u=tuple(t+rng.randrange(1,3) if i in move else t for i,t in enumerate(l))
        levels=sorted(set(range(min(l),max(u)+1)))
        C=g.constraints(l,u)
        e=g.both(l,u)
        if e is not None:
            assert judge(n,E,l,u,e['clocks'],levels)
            assert all(a<=v<=b for a,v,b in zip(l,e['clocks'],u))
        exists=False
        best=None;top=g.upper_births(u)
        if z<100:
            for x in product(*(range(a,b+1) for a,b in zip(l,u))):
                exists=judge(n,E,l,u,x,levels) or exists
                nr+=1
                if z<50 and judge(n,E,l,u,x,levels,True):
                    bb=g.upper_births(x)
                    d=max((top[k]-bb[k] for k in top),default=0)
                    if best is None or d<best:best=d
            assert (e is not None)==exists
            if z<50:
                d,a,_=g.min_early(l,u)
                assert d==best and judge(n,E,l,u,a['clocks'],levels,True)
                earlyct+=1
        for bits in product((0,1),repeat=len(move)):
            hold={i for i,x in zip(sorted(move),bits) if x}
            L=tuple(b if i in hold else a for i,(a,b) in enumerate(zip(l,u)))
            simple=all(not (ban&hold) and not any(x in hold and y in hold for x,y in pair)
                       for ban,pair,need in C)
            assert simple==preserve_connections(n,E,l,u,L,levels)
            flags+=1
        nc+=1
    print(f"author cold: {nc} cacti, {nr} exact integral clock profiles, {flags} flag/pair certificates against independent BFS, {earlyct} optimum loss tests")
    print("cycle-gap conflict, forced early triangle, flexible edge, unsupported theta controls verified")

if __name__=="__main__": main()

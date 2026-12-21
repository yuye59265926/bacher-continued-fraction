
"""A476: synchronized two-cover capacity repair, and a protected odd-path pin.
Dependency: A475 (loads A474 and A473).  All circuits and labels are physical.
"""
from pathlib import Path
from runpy import run_path
from itertools import product
from collections import defaultdict,deque
U=run_path(str(Path(__file__).with_name("t-tool-2026-bf-protected-palette-domains.py")))
A=U["A"]

def capacity_instance(E,F,G,leaves,x,y,palF,palG,protected=()):
    """All fixed-palette choices, even those infeasible if made alone."""
    p=A["check"](E,F,leaves)
    A0=A["singleton"](E,F,leaves,x);B0=A["singleton"](E,G,leaves,y)
    r=tuple(2-a-b for a,b in zip(A0,B0));D=set(protected)|set(p)
    V=[];loc=defaultdict(list)
    for side,Z,t,pal in ((0,F,x,palF),(1,G,y,palG)):
        a,b=sorted(pal);tag=Z[p[t]]
        if not 0<=a<b<6 or bool(tag>>a&1)==bool(tag>>b&1):raise ValueError("cross-group palette")
        for aa,bb,K in U["closed_moves"](E,Z,D,(a,b)):
            k=len(V)+1;V.append((side,a,b,K))
            for i in K:loc[i].append((k,-1 if (Z[i]&((1<<a)|(1<<b))&tag) else +1))
    clauses=[]
    for e,w in enumerate(r):
        M=tuple(loc[e]);assert len(M)<=2
        for z in product((0,1),repeat=len(M)):
            if 0<=w-sum(q*t for (_,q),t in zip(M,z))<=2:continue
            C=tuple(i if not t else -i for (i,q),t in zip(M,z))
            clauses.append((e,C))
    return dict(variables=tuple(V),stems=p,clauses=tuple(clauses),residue=r)

def satisfies(clauses,word):
    return all(any((i>0)==bool(word[abs(i)-1]) for i in C) for C in clauses)

def components(adj):
    n=len(adj);rev=[set() for _ in adj]
    for i,Q in enumerate(adj):
        for j in Q:rev[j].add(i)
    seen=set();order=[]
    for i in range(n):
        if i in seen:continue
        S=[(i,False)]
        while S:
            v,e=S.pop()
            if e:order.append(v);continue
            if v in seen:continue
            seen.add(v);S.append((v,True));S.extend((u,False) for u in sorted(adj[v],reverse=True))
    part=[-1]*n;t=0
    for i in reversed(order):
        if part[i]>=0:continue
        part[i]=t;Q=[i]
        for v in Q:
            for w in rev[v]:
                if part[w]<0:part[w]=t;Q.append(w)
        t+=1
    return tuple(part)

def sat(n,clauses):
    """2-SAT on signed 1-based literals; returns one word or None."""
    clauses=tuple(clauses)
    G=[set() for _ in range(2*n)]
    for C in clauses:
        if not C:return None
        if any(not 1<=abs(x)<=n for x in C) or len(C)>2:raise ValueError
        a,b=(2*(abs(x)-1)+(x<0) for x in (C if len(C)==2 else C*2))
        G[a^1].add(b);G[b^1].add(a)
    P=components(G)
    if any(P[2*i]==P[2*i+1] for i in range(n)):return None
    w=tuple(P[2*i]>P[2*i+1] for i in range(n))
    assert satisfies(clauses,w)
    return w

def bundle_schedule(clauses,old,new):
    """Necessary precedence and a monotone capacity-feasible schedule in SCC bundles."""
    clauses=tuple(clauses)
    if not satisfies(clauses,old) or not satisfies(clauses,new) or len(old)!=len(new):raise ValueError
    vars=tuple(i for i,(x,y) in enumerate(zip(old,new)) if x!=y)
    pos={i:j for j,i in enumerate(vars)};G=[set() for _ in vars]
    for C in clauses:
        I={i for i in C if bool(old[abs(i)-1])==(i>0)}
        J={i for i in C if bool(new[abs(i)-1])==(i>0)}
        if not I&J:
            i,=I;j,=J
            G[pos[abs(j)-1]].add(pos[abs(i)-1])
    H=components(G)
    S=tuple(tuple(v+1 for v,h in zip(vars,H) if h==i) for i in sorted(set(H)))
    W=list(old)
    for Q in S:
        for i in Q:W[i-1]=new[i-1]
        assert satisfies(clauses,W)
    return S

def realize(E,F,G,leaves,x,y,instance,word):
    """Each chosen actual BF closed component is flipped in its own source."""
    if len(word)!=len(instance["variables"]) or not satisfies(tuple(C for _,C in instance["clauses"]),word):
        raise ValueError("word is not capacity-feasible")
    Z=[tuple(F),tuple(G)]
    for t,(j,a,b,K) in zip(word,instance["variables"]):
        if t:Z[j]=U["change"](Z[j],(a,b,K))
    r=A["exact"](E,*Z,leaves,x,y)
    assert r["state"]!="capacity"
    return (*Z,r)

def odd_path_pin(E,F,G,leaves,x,y,path,protected):
    """Certificate conditional on future A(uv)=1 and preserving these protected labels.

    The exact supplied G need not be reachable from any other seed.  All G' with
    the same protected labels are covered by the local argument on the closing edge.
    """
    path=tuple(path)
    if len(path)<3 or len(path)%2!=1 or len(set(path))!=len(path):raise ValueError("simple even-length path required")
    p=A["check"](E,F,leaves);A["check"](E,G,leaves)
    m=A["singleton"](E,F,leaves,x);n=A["singleton"](E,G,leaves,y);D=set(protected)
    I={e:i for i,e in enumerate(E)}
    J=tuple(I[tuple(sorted((a,b)))] for a,b in zip(path,path[1:]))
    if not set(J)<=D or any(m[i]+n[i]!=1 for i in J):return None
    u,v=path[0],path[-1];closing=I.get(tuple(sorted((u,v))))
    if closing is None or m[closing]!=1:return None
    tag=G[p[y]];Z={}
    for q in (u,v):
        Z[q]=tuple((i,G[i]&tag) for i,e in enumerate(E) if i!=closing and i in D and q in e and (G[i]&tag))
    if not Z[u] or not Z[v]:return None
    for i,a in Z[u]:
        for j,b in Z[v]:
            if a|b==tag:return dict(path=path,closing=closing,blocks=(i,j),second_colors=tag)

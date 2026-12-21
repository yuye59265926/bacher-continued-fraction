
"""A474: exact fixed-palette external domain for cross-cover BF residual.
Dependency: A473 in the same directory.  Physical edge/vertex names only.
"""
from pathlib import Path
from runpy import run_path
from collections import defaultdict
A=run_path(str(Path(__file__).with_name("t-tool-2026-bf-cross-cover-twin-residual.py")))

def two_color_components(E,Z,a,b):
    q=(1<<a)|(1<<b);V=defaultdict(list)
    for i,((u,v),z) in enumerate(zip(E,Z)):
        if (z&q).bit_count()==1:V[u].append((v,i));V[v].append((u,i))
    S=set(V)
    while S:
        a=min(S);S.remove(a);Q=[a];C=set()
        for u in Q:
            for v,j in V[u]:
                C.add(j)
                if v in S:Q.append(v);S.remove(v)
        yield tuple(sorted(C)),all(len(V[u])==2 for u in Q)

def one_path(E,K):
    V=defaultdict(set)
    for j in K:
        u,v=E[j];V[u].add(v);V[v].add(u)
    if len(V)!=len(K)+1 or any(len(Q)>2 for Q in V.values()):return False
    f=min(V);S={f};Q=[f]
    for u in Q:
        for v in V[u]-S:S.add(v);Q.append(v)
    return len(S)==len(V)

def cluster(H):
    S=set(range(len(H)));R=[]
    while S:
        t=min(S);S.remove(t);Q=[t]
        for a in Q:
            for b in sorted(S&H[a]):Q.append(b);S.remove(b)
        R.append(tuple(sorted(Q)))
    return tuple(R)

def domain(E,F,G,leaves,x,y,a,b,protected=()):
    """All capacity-feasible components for this true fixed palette and protected set.

    x,y are zero-based leaves. a is an actual color of F's x twin, b is not.
    protected consists of edge *indices*; cap stubs are always also protected.
    Starting a+b capacity must hold. Result describes exactly this fixed palette,
    not arbitrary moving palettes or other starting covers.
    """
    z=A["exact"](E,F,G,leaves,x,y)
    if z["state"]=="capacity":raise ValueError("initial cross capacity required")
    p=A["check"](E,F,leaves)
    if not(0<=a<6 and 0<=b<6 and (F[p[x]]>>a)&1 and not((F[p[x]]>>b)&1)):
        raise ValueError("one true color within the selected F-twin and one outside it")
    r=z["R"];C=tuple(P for _,P in z["cycles"]);S=[]
    frozen=set(protected)|set(p)
    if not frozen<=set(range(len(E))):raise ValueError("unknown protected edge")
    for K,closed in two_color_components(E,F,a,b):
        if not closed or frozen.intersection(K):continue
        assert len(K)%2==0
        if any(not(0<=r[i]+(1 if F[i]>>a&1 else -1)<=2) for i in K):
            continue
        S.append(K)
    s=len(C);H=[set() for _ in range(s+len(S))];clean=True;touch={}
    for i,K in enumerate(S):
        for j,Q in enumerate(C):
            D=set(Q)&set(K)
            if not D:continue
            touch[i,j]=tuple(sorted(D))
            if not one_path(E,D):clean=False
            H[s+i].add(j);H[j].add(s+i)
    Q=cluster(H)
    Forest=all(sum(len(H[i]) for i in B)==2*(len(B)-1) for B in Q)
    odd=tuple(tuple(i for i in B if i<s and len(C[i])%2) for B in Q)
    obstruction=tuple((B,m) for B,m in zip(Q,odd) if len(m)%2)
    result=dict(residue=r,old_cycles=C,eligible=tuple(S),contacts=touch,
                clusters=Q,odd_counts=tuple(map(len,odd)),forest=Forest,one_path=clean,
                obstruction=obstruction,labels=None,resolved=None)
    if obstruction:
        result["state"]="locked"
    elif clean and Forest:
        J=tuple(sorted(i for K in S for i in K));FF=list(F)
        for i in J:FF[i]^=(1<<a)|(1<<b)
        assert all(FF[i]==F[i] for i in frozen)
        z1=A["exact"](E,FF,G,leaves,x,y)
        assert z1["state"]=="good"
        result.update(state="forest_success",labels=tuple(FF),resolved=z1)
    elif z["state"]=="good":
        result.update(state="already_even",labels=tuple(F),resolved=z)
    else:
        result["state"]="unknown"
    return result

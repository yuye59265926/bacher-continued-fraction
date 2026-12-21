"""A460: physical Tutte proof trees for #936, Python 3.10+. Needs A459.
bit_matcher is exponential; a polynomial perfect-matching oracle can
replace it. verify_tree never calls any matching oracle.
"""
from functools import lru_cache
from pathlib import Path
from runpy import run_path
T=run_path(str(Path(__file__).with_name("t-tool-2026-bf-trajectory-spines.py")))

def instance(n,E,c,i):
    old=T["turn"](n,E,c,i+1,back=True)
    move=T["turn"](n,E,c,i+1)
    s,t=n+i%5,n+(i+1)%5
    E=tuple(E); retained={j for j,k in enumerate(c) if k==2}
    omit=set(old["companion_vertices"])| (set(range(n,n+5))-{s,t})
    for j in retained:
        u,v=E[j]
        if u in omit or v in omit:omit.update((u,v))
    U=set(range(n+5))-omit
    R=tuple(j for j in sorted(retained) if set(E[j])<=U)
    assert {v for j in R for v in E[j]}==U-{s,t} and 2*len(R)==len(U)-2
    index={j:z for z,F in enumerate(move["loops"]) for j in F}
    gates={}
    for j,e in enumerate(E):
        if not set(e)<=U or j in R:continue
        k=move["seed"][j]
        if j in index:
            assert k in (0,2);gates[j]=(index[j],int(k!=0))
        elif k==0:gates[j]=None
    return dict(n=n,phase=i,pole=E,graph=E+tuple((n+j,n+(j+2)%5) for j in range(5)),
                seed=tuple(c),ref=R,vertices=frozenset(U),terminals=(s,t),
                gates=gates,cycles=move["loops"],plain_right=move["seed"])

def allowed(D,fixed):
    if any(not 0<=j<len(D["cycles"]) or b not in (0,1) for j,b in fixed.items()):
        raise ValueError("bad switch")
    return D["ref"]+tuple(j for j,g in D["gates"].items()
         if g is None or g[0] not in fixed or fixed[g[0]]==g[1])

def bit_matcher(V,E,J):
    if len(V)%2:return None
    adj={v:[] for v in V}
    for j in J:
        u,v=E[j]
        if u in V and v in V:
            adj[u].append((v,j));adj[v].append((u,j))
    @lru_cache(None)
    def visit(A):
        if not A:return ()
        best=None
        for u,L in adj.items():
            if A>>u&1:
                S=[(u,v,j) for v,j in L if A>>v&1]
                if not S:return None
                if best is None or len(S)<len(best):best=S
                if len(best)==1:break
        for u,v,j in best:
            q=visit(A^(1<<u)^(1<<v))
            if q is not None:return (j,)+q
        return None
    return visit(sum(1<<v for v in V))

def alternating(D,J,P):
    P=set(P);E=D["graph"];V=D["vertices"];s,t=D["terminals"]
    if not P<=set(J) or sorted(v for j in P for v in E[j])!=sorted(V):
        raise ValueError("not a perfect matching")
    adj={v:[] for v in V}
    for j in P^set(D["ref"]):
        u,v=E[j];adj[u].append((v,j));adj[v].append((u,j))
    a=s;prev=-1;ans=[]
    while a!=t:
        (a,j),=tuple((v,j) for v,j in adj[a] if j!=prev)
        ans.append(j);prev=j
    return tuple(ans)

def demands(D,path):
    d={}
    for j in path:
        g=D["gates"].get(j)
        if g is not None:d.setdefault(g[0],set()).add(g[1])
    return d

def components(V,E,J):
    adj={v:[] for v in V}
    for j in J:
        u,v=E[j]
        if u in adj and v in adj:adj[u].append(v);adj[v].append(u)
    out=[];rem=set(V)
    for v in sorted(V):
        if v not in rem:continue
        Q=[v];rem.remove(v)
        for x in Q:
            for y in adj[x]:
                if y in rem:rem.remove(y);Q.append(y)
        out.append(frozenset(Q))
    return tuple(out)

def barrier(D,J,matcher=bit_matcher):
    """Gallai--Edmonds exposed-neighbour barrier, given no perfect matching."""
    V=D["vertices"];E=D["graph"];s,t=D["terminals"]
    exposed={s,t}
    for v in sorted(V-{s,t}):
        if matcher(V-{v,s},E,J) is not None or matcher(V-{v,t},E,J) is not None:
            exposed.add(v)
    return tuple(sorted({a for j in J for a,b in (E[j],E[j][::-1])
                         if b in exposed and a not in exposed}))

def audit(D,fixed,barrier,*,cut_premise=False):
    """Physical exit audit. Premise: girth >=5 and all cyclic cuts <=5
    separate a pentagon. Caller verifies that premise on the original graph.
    Inter-odd deleted edges count twice, stored distinctly as well.
    """
    X=set(barrier);V=D["vertices"];E=D["graph"];S=set(D["ref"])
    J=set(allowed(D,fixed));s,t=D["terminals"]
    if not X<=V:raise ValueError("barrier uses a removed vertex")
    odd=[K for K in components(V-X,E,J) if len(K)%2]
    if len(odd)!=len(X)+2:raise ValueError("invalid physical Tutte barrier")
    assert not X&{s,t} and any(s in K for K in odd) and any(t in K for K in odd)
    assert not any({s,t}<=K for K in odd)
    parts=[];deleted=[];counts=[0,0,0]
    for K in odd:
        b=tuple(j for j,(u,v) in enumerate(E) if (u in K)!=(v in K))
        exits=tuple(j for j in b if j in S)
        assert len(exits)==int(not (K&{s,t})) and all(set(E[j])&X for j in exits)
        gone=tuple(j for j in b if j not in J)
        deleted.extend(gone)
        counts[0 if len(K)==1 else 1 if len(K)<=5 else 2]+=1
        if cut_premise:
            assert len(b)>=(3 if len(K)==1 else 5 if len(K)<=5 else 7)
            assert D["n"]+5-len(K)>5
        parts.append((tuple(sorted(K)),b,exits,gone))
    ne=len(D["pole"])
    hat=[j for j in deleted if j>=ne];inside=[j for j in deleted if j<ne]
    assert len(hat)==len(set(hat))==4
    if cut_premise:assert len(inside)>=2+2*counts[1]+4*counts[2]
    return dict(barrier=tuple(sorted(X)),odd=tuple(parts),size_counts=tuple(counts),
                removed_incidences=tuple(deleted),removed_distinct=tuple(sorted(set(deleted))),
                noncap_incidences=tuple(inside),noncap_distinct=tuple(sorted(set(inside))))

def solve(D,matcher=bit_matcher):
    """Exact for this actual initial seed and the #936 coherent-star class."""
    def go(fixed):
        J=allowed(D,fixed);P=matcher(D["vertices"],D["graph"],J)
        if P is None:
            X=barrier(D,J,matcher);audit(D,fixed,X)
            return {"barrier":X}
        path=alternating(D,J,P);v=demands(D,path)
        j=next((k for k in sorted(v) if len(v[k])==2),None)
        if j is None:
            U=dict(fixed)|{k:next(iter(w)) for k,w in v.items()}
            right=list(D["plain_right"])
            for h,z in U.items():
                if z:
                    for b in D["cycles"][h]:right[b]=2-right[b]
            o=T["outer_complete"](D["n"],D["pole"],D["seed"],tuple(right),D["phase"])
            assert o["labels"] is not None
            return dict(labels=o["labels"],choices=tuple(sorted(U.items())),path=path)
        assert j not in fixed
        children=[]
        for b in (0,1):
            r=go(dict(fixed)|{j:b})
            if "labels" in r:return r
            children.append(r)
        return dict(cycle=j,matching=P,children=tuple(children))
    return go({})

def verify_tree(D,tree,*,cut_premise=False):
    leaves=[]
    def go(K,fixed):
        if "barrier" in K:
            leaves.append((tuple(sorted(fixed.items())),
                           audit(D,fixed,K["barrier"],cut_premise=cut_premise)))
            return
        j=K["cycle"]
        if j in fixed or not 0<=j<len(D["cycles"]) or len(K["children"])!=2:
            raise ValueError("not an exhaustive split")
        p=alternating(D,allowed(D,fixed),K["matching"])
        if demands(D,p).get(j)!={0,1}:raise ValueError("no mixed physical cycle")
        for b,Q in enumerate(K["children"]):go(Q,dict(fixed)|{j:b})
    go(tree,{})
    return tuple(leaves)

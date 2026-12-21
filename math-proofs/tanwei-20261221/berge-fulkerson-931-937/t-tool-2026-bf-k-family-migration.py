"""A461: K-family Tutte migration, all-phase room and repair distances.
Needs A460 and A459 in this directory. Input is a real pentagon pole and a
genuine seed at phase i. All reductions preserve original edge/vertex IDs.
"""
from functools import lru_cache
from itertools import product
from pathlib import Path
from runpy import run_path

A=run_path(str(Path(__file__).with_name("t-tool-2026-bf-central-tutte-cuts.py")))
T=A["T"]

def family(n,E,c,i):
    """The immediate genuine K successors allowing any same-colour closed turns."""
    M=T["turn"](n,E,c,i)
    X=A["instance"](n,E,M["seed"],i)
    V=X["vertices"];G=X["graph"]
    raw=tuple(j for j,(u,v) in enumerate(G) if u in V and v in V)
    assert all(j in raw for R in M["loops"] for j in R)
    return dict(n=n,pole=tuple(E),seed=tuple(c),phase=i,base=M["seed"],
                first=M["loops"],vertices=V,physical=raw,ref0=X)

def successors(H):
    for x in product((0,1),repeat=len(H["first"])):
        right=list(H["base"])
        for p,L in zip(x,H["first"]):
            if p:
                for j in L:right[j]=2-right[j]
        D=A["instance"](H["n"],H["pole"],tuple(right),H["phase"])
        assert D["vertices"]==H["vertices"]
        yield x,D

def merged(H,all_options=None):
    """Union of real candidate support over both stages, not one actual phase."""
    z=successors(H) if all_options is None else all_options
    return tuple(sorted({e for _,D in z for e in A["allowed"](D,{})}))

def audit_common(H,J,X,*,cut_premise=False):
    """Check a barrier simultaneously for every immediate retained singleton.
    Cycles below are in the bipartite multigraph of odd-block IDs and X IDs.
    """
    J=frozenset(J);base=H["ref0"];G=base["graph"]
    if not J<=set(H["physical"]) or not set(base["ref"])<=J:
        raise ValueError("not a room subgraph containing the shared references")
    if not all(j in J for C in H["first"] for j in C):
        raise ValueError("missing one reference parity")
    simp=dict(base,gates={j:None for j in J if j not in base["ref"]})
    Q=A["audit"](simp,{},X,cut_premise=cut_premise)
    X=set(X);moved_blocks=set();moved_X=set();reports=[]
    for j,C in enumerate(H["first"]):
        pair=({},{});by_contact=({},{});s0=set(base["ref"])
        for k,(U,_,_,_) in enumerate(Q["odd"]):
            U=set(U)
            out=[z for z in C if (G[z][0] in U)!=(G[z][1] in U)]
            if not out:continue
            if len(out)!=2 or sum(z in s0 for z in out)!=1:
                raise ValueError("unbalanced physical switch on odd block")
            if U&set(base["terminals"]) or k in moved_blocks:
                raise ValueError("moving anchored or doubly owned block")
            moved_blocks.add(k)
            for z in out:
                p=int(z not in s0)
                v=next(t for t in G[z] if t not in U)
                if v not in X:raise ValueError("transported exit misses Tutte set")
                pair[p][k]=v;by_contact[p][k]=z
        assert len(set(pair[0].values()))==len(set(pair[1].values()))==len(pair[0])
        Y=set(pair[0].values()); assert Y==set(pair[1].values()) and not Y&moved_X
        moved_X|=Y
        inv={v:k for k,v in pair[0].items()}; nxt={k:inv[v] for k,v in pair[1].items()}
        rem=set(nxt);sizes=[]
        while rem:
            r=min(rem); k=r; l=0
            while k in rem:
                rem.remove(k);k=nxt[k];l+=1
            assert k==r;sizes.append(l)
        reports.append(dict(cycle=j,affected=len(nxt),sizes=tuple(sorted(sizes)),
            changed=sum(k!=v for k,v in nxt.items()),
            contact=tuple((k,pair[0][k],by_contact[0][k],pair[1][k],by_contact[1][k]) for k in sorted(nxt))))
    budget=None
    if J==set(H["physical"]):
        assert len(Q["noncap_distinct"])==len(Q["noncap_incidences"])
        W=set(range(H["n"]+5))-set(H["vertices"]);g=len(W)-4
        extra=sum(u in W and v in W for u,v in G)-g-3
        egress=sum((u in W)!=(v in W) for u,v in H["pole"])
        assert extra>=0 and egress==g+2-2*extra
        _,a,b=Q["size_counts"]
        if cut_premise:assert 2*a+4*b<=g-2*extra
        budget=(g,extra,egress)
    return {"audit":Q,"transport":tuple(reports),"physical_budget":budget}

def min_room_matching(V,G,Q,fav):
    """Minimum number of actual room edges not in fav (exponential toy oracle)."""
    fav=frozenset(fav)
    simple=A["bit_matcher"](V,G,tuple(j for j in Q if j in fav))
    if simple is not None:return 0,simple
    nbr={v:[] for v in V}
    for j in Q:
        u,v=G[j]; nbr[u].append((v,j));nbr[v].append((u,j))
    @lru_cache(None)
    def rec(U):
        if not U:return 0,()
        cand=None
        for v,L in nbr.items():
            if not U>>v&1:continue
            K=tuple((v,w,j) for w,j in L if U>>w&1)
            if not K:return None
            if cand is None or len(K)<len(cand):cand=K
            if len(K)==1:break
        R=None
        for v,w,j in cand:
            z=rec(U^(1<<v)^(1<<w))
            if z is not None:
                t=z[0]+(j not in fav)
                if R is None or t<R[0]:R=(t,(j,)+z[1])
        return R
    return rec(sum(1<<j for j in V))

def profile(H,oracle=min_room_matching):
    """Exact (mu,nu) on the K family; None,None is physical-room failure.

    mu measures releases outside the union of all actual physical support.
    nu measures releases after selecting both coherent sets of closures.
    If nu=0, labels certify a genuine BF cover. A positive value is only
    an edge-release distance; not a feasible repair or a graph editing plan.
    """
    D0=H["ref0"];G=D0["graph"];V=H["vertices"];Q=H["physical"]
    allx=tuple(successors(H));J=merged(H,allx)
    low=oracle(V,G,Q,J)
    if low is None:return dict(mu=None,nu=None,union=J,labels=None)
    upper=None
    for x,D in allx:
        for y in product((0,1),repeat=len(D["cycles"])):
            K=A["allowed"](D,dict(enumerate(y)))
            p=oracle(V,G,Q,K)
            if p is None:raise ValueError("inconsistent weighted oracle")
            if upper is None or p[0]<upper[0]:
                upper=(p[0],p[1],x,y,D,K)
            if upper[0]==low[0]:break
        if upper[0]==low[0]:break
    best,M,x,y,D,K=upper
    labels=None
    if not best:
        right=list(D["plain_right"])
        for b,C in zip(y,D["cycles"]):
            if b:
                for j in C:right[j]=2-right[j]
        W=T["outer_complete"](D["n"],D["pole"],D["seed"],tuple(right),D["phase"])
        labels=W["labels"];assert labels is not None
    return dict(mu=low[0],nu=best,union=J,matching=M,x=x,y=y,chosen=K,labels=labels)

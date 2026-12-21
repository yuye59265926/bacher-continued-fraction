"""A462: native-major Kempe room migration and least-departure seed choice.
Same-directory A461/A460/A459. Vertex and edge labels are physical.
"""
from itertools import combinations
from pathlib import Path
from runpy import run_path
K=run_path(str(Path(__file__).with_name("t-tool-2026-bf-k-family-migration.py")))
A=K["A"];T=K["T"]

def frame(n,E,c,p):
    """Both adjacent raw rooms, measured using the SAME actual major row."""
    p%=5; I=T["seed"](n,E,c,p)
    U0=A["instance"](n,E,c,(p-1)%5)
    H=K["family"](n,E,c,p)
    V0=U0["vertices"];V1=H["vertices"];G=U0["graph"]
    s=n+p;t=n+(p+1)%5
    stub=I[t][0]; b=next(v for v in E[stub] if v<n)
    e,=tuple(j for j in I[b] if c[j]==0)
    mate=next(v for v in E[e] if v!=b)
    M=tuple(j for j,k in enumerate(c) if k==0)
    M0=tuple(j for j in M if set(G[j])<=V0)
    M1=tuple(j for j in M if set(G[j])<=V1)
    def check(V,R,ends):
        assert sorted(v for j in R for v in G[j])==sorted(V-set(ends))
    check(V0,M0,(s,mate));check(V1,M1,(t,s))
    assert (b in V1)==(mate in V1) and b not in V0 and mate in V0
    released=tuple(j for j in M1 if j!=e and not set(E[j])<=V0)
    assert all(not set(E[j])&V0 for j in released)
    assert {v for j in released for v in E[j]} == (V1-V0)-{t,b}
    J0=tuple(j for j,(u,v) in enumerate(G) if u in V0 and v in V0)
    old=dict(graph=G,vertices=V0,ref=M0,terminals=(mate,s))
    new=dict(graph=G,vertices=V1,ref=M1,terminals=(t,s))
    return dict(family=H,old=old,new=new,old_edges=J0,new_edges=H["physical"],
                released=released,seam=(stub,e),foot=b,foot_mate=mate)

def migration(F,oracle=K["min_room_matching"]):
    """Exact released-pair cost in new augmenting paths. None means no room PM."""
    old,new=F["old"],F["new"];G=new["graph"];V=new["vertices"]
    R=F["released"];L=F["new_edges"]
    opt=oracle(V,G,L,R)
    if opt is None:
        return dict(release=None,path=None,inherited=None)
    _,P=opt
    cost=len(set(R)-set(P))
    path=A["alternating"](new,L,P)
    assert path[:2]==F["seam"] and len(set(path)&set(R))==cost
    inherited=path[2:] if not cost else None
    if inherited is not None:
        assert set(inherited)<=set(F["old_edges"])
        assert A["alternating"](old,F["old_edges"],
            set(old["ref"])^set(inherited))==inherited
    return dict(release=cost,path=path,inherited=inherited,matching=P)

def next_native(F):
    H=F["family"];n=H["n"];p=H["phase"];E=H["pole"]
    c=T["turn"](n,E,H["seed"],p,saturate=True)["seed"]
    D=A["instance"](n,E,c,p)
    assert D["vertices"]==F["new"]["vertices"] and set(D["ref"])==set(F["new"]["ref"])
    return D

def lift_native(F,path):
    """Try a real M-augmenting path at the all-on first successor.
    Returns None if its later literal gate choices conflict or forbid it.
    """
    D=next_native(F); R=F["new"]; J=A["allowed"](D,{})
    P=set(R["ref"])^set(path)
    if not P<=set(J):return None
    if A["alternating"](R,J,P)!=tuple(path):raise ValueError("not the ordered true augmenting path")
    v=A["demands"](D,path)
    if any(len(q)>1 for q in v.values()):return None
    right=list(D["plain_right"]); picks=[]
    for j,q in sorted(v.items()):
        z,=q;picks.append((j,z))
        if z:
            for e in D["cycles"][j]:right[e]=2-right[e]
    W=T["outer_complete"](D["n"],D["pole"],D["seed"],tuple(right),D["phase"])
    assert W["labels"] is not None
    return dict(labels=W["labels"],choices=tuple(picks),path=tuple(path))

def choose(F):
    """Exact least number of native-major cycle departures yielding a true BF.
    Exponential in the first and second actual closed-circle counts.
    """
    H=F["family"]; n=H["n"]; E=H["pole"];p=H["phase"]
    B=tuple(H["first"]); k=len(B); all_on=next_native(F); tested=[]
    for r in range(k+1):
        for offs in combinations(range(k),r):
            c=list(all_on["seed"])
            for j in offs:
                for e in B[j]:c[e]=2-c[e]
            D=A["instance"](n,E,tuple(c),p)
            w=A["solve"](D)
            tested.append((offs,w))
            if "labels" in w:
                return dict(departures=r,offs=offs,labels=w["labels"],tested=tuple(tested))
    return dict(departures=None,offs=None,labels=None,tested=tuple(tested))

def release_certificate(F,limit):
    """Independent Tutte certificate that no augmenting path costs <= limit.
    First isolate individually unavoidable departures, then split the rest.
    Empty-room/disconnected extremes can just use standard A460 instead.
    """
    D=F["new"]; V=D["vertices"]; L=F["new_edges"];G=D["graph"];R=F["released"]
    if not 0<=limit<len(R):raise ValueError("use a proper restricted budget")
    fixed=[];branches=[]
    for j in R:
        U=V-set(G[j])
        if A["bit_matcher"](U,G,L) is None:
            fixed.append((j,A["barrier"](dict(D,vertices=U),tuple(k for k in L if set(G[k])<=U))))
    force={j for j,_ in fixed}
    if len(force)<=limit:
        for J in combinations([j for j in R if j not in force],limit-len(force)):
            keep=set(R)-force-set(J); U=V-{w for j in keep for w in G[j]}
            if (P:=A["bit_matcher"](U,G,L)) is not None:
                return dict(matching=tuple(sorted(set(P)|keep)))
            branches.append((J,A["barrier"](dict(D,vertices=U),tuple(k for k in L if set(G[k])<=U))))
    return dict(forced=tuple(fixed),branches=tuple(branches))

def verify_release(F,limit,cert):
    """Check the certificate without a matching solver. Each kept pair is M."""
    D=F["new"]; V=D["vertices"];L=F["new_edges"];G=D["graph"];R=F["released"]
    if not 0<=limit<len(R):raise ValueError("invalid budget")
    def test(keep,X):
        U=V-{v for j in keep for v in G[j]};X=set(X)
        assert X<=U and sum(len(Y)%2 for Y in A["components"](U-X,G,L))==len(X)+2
    forced=dict(cert["forced"])
    assert set(forced)<=set(R) and len(forced)==len(cert["forced"])
    for j,X in forced.items():test({j},X)
    other=[j for j in R if j not in forced]; opts=dict(cert["branches"])
    wanted=set(combinations(other,limit-len(forced))) if len(forced)<=limit else set()
    assert set(opts)==wanted and len(opts)==len(cert["branches"])
    for J,X in opts.items():test(set(other)-set(J),X)
    return len(forced),len(opts)

"""A464: genuine central Kempe ears, anchored obstruction and four-foot splice.
Needs A459 alongside. The phase i refers to the start of the five-row star;
left seed has phase i+1 and middle successor has phase i+2. The pentagon-capped
pole must not have an ordinary 3-edge-colouring; no full BF-menu claim.
"""
from pathlib import Path
from runpy import run_path
T=run_path(str(Path(__file__).with_name("t-tool-2026-bf-trajectory-spines.py")))

def walk(E,I,edges,s):
    """A path trace starting at a specified degree-one vertex."""
    edges=set(edges);V=[s];P=[]
    for v in V:
        F=[j for j in I[v] if j in edges]
        if not F:break
        if len(F)!=1:raise ValueError("not starting at a path end")
        j=F[0];edges.remove(j)
        a,b=E[j];P.append(j);V.append(a+b-v)
    return tuple(V),tuple(P)

def build(n,E,left,i):
    I=T["seed"](n,E,left,i+1)
    C=T["turn"](n,E,left,i+1,I=I)
    right=C["seed"]
    Z=T["outer_complete"](n,E,left,right,i)
    K=tuple(map(frozenset,C["loops"]))
    P=walk(E,I,C["main"],n+(i+1)%5)
    S=frozenset(j for j,x in enumerate(left) if x==2)
    L=walk(E,I,Z["left"]["companion"],n+(i+3)%5)
    R=walk(E,I,Z["right"]["companion"],n+i%5)
    D=S&set(L[1])&set(R[1])
    assert sum(1<<j for j in D)==Z["defect"]
    ears=[];f=[];q=set(R[1]);V=set(P[0])
    for j in L[1]+(-1,):
        if j in q:f.append(j)
        elif f:
            tail=set(E[f[0]])&V; head=set(E[f[-1]])&V
            assert f[0] in S and f[-1] in S
            vertices={v for h in f for v in E[h]}
            on=vertices&V
            assert len(on)==2 and tail and head and on==tail|head
            ears.append((tuple(f),tuple(sorted(on)),sum(j in S for j in f)))
            f=[]
    assert sum(k for _,_,k in ears)==len(D)
    own={j:h for h,A in enumerate(K) for j in A}
    buckets=[];locked=[]
    for _,A in (L,R):
        pos=[p for p,j in enumerate(A) if j in D]
        a=tuple(sorted({own[j] for j in A[:pos[0]] if j in own})) if pos else ()
        b=tuple(sorted({own[j] for j in A[pos[-1]+1:] if j in own})) if pos else ()
        buckets.append((a,b))
        m=[p for p,j in enumerate(A) if j in own]
        locked.append(frozenset(A[:m[0]]+A[m[-1]+1:]) if m else frozenset(A))
    # Every vertex/edge in terminal prefixes before the first variable
    # major edge belongs to that guard for every independent choice.
    return dict(n=n,E=E,I=I,i=i,left=tuple(left),right=right,K=K,P=P,S=S,L=L,R=R,
                bad=D,ears=tuple(ears),buckets=tuple(buckets),
                locked_bad=S&locked[0]&locked[1])

def flip(c,C,k):
    return tuple(k-x if j in C else x for j,x in enumerate(c))

def realise(W,x=(),y=()):
    A=frozenset().union(*(W["K"][j] for j in x))
    B=frozenset().union(*(W["K"][j] for j in y))
    ans=T["outer_complete"](W["n"],W["E"],flip(W["left"],A,1),
                             flip(W["right"],B,2),W["i"])
    assert all(ans["defect"]>>j&1 for j in W["locked_bad"])
    return ans

def four_feet(W,h,side="right"):
    """Exact one-circuit test when exactly two old guard cuts enclose all bad edges.
    In model terms, the other side is held fixed. Returns the actual bare wire.
    """
    if side not in ("left","right"):raise ValueError("bad side")
    left=side=="left"; side0="L" if left else "R";opp="R" if left else "L"
    V,P=W[side0];C=W["K"][h]
    H=tuple(k for k,j in enumerate(P) if j in C)
    B=tuple(k for k,j in enumerate(P) if j in W["bad"])
    if len(H)!=2 or not B or not all(H[0]<p<H[1] for p in B):
        return {"eligible":False,"contacts":H,"bad_positions":B}
    a,b=H; out=(V[a],V[b+1]); inward=(V[a+1],V[b])
    c=flip(W[side],C,1 if left else 2)
    E=W["E"];I=W["I"];n=W["n"]
    fixed={j for j,u in enumerate(c) if u==0}|set(W["S"])
    wires=fixed-set(P)
    V0,A=walk(E,I,wires,out[0])
    dirt=tuple(sorted((set(V0)&set(W[opp][0]))&set(range(n))))
    separates=V0[-1]==out[1]
    yes=separates and not dirt
    check=realise(W,(h,) if left else (),() if left else (h,))
    assert yes==(check["labels"] is not None)
    return dict(eligible=True,contacts=H,bad_positions=B,out=out,inward=inward,
                vertices=V0,wire=A,removed=separates,dirty=dirt,repair=yes)

def ear_floor(W,girth=5):
    """Pure-window lower bound from actual common ears and girth assumption.
    If the caller does not know the girth, use girth=0 for the unconditional part.
    This is not invariant under closed-circuit switches.
    """
    pos={u:j for j,u in enumerate(W["P"][0])}
    return sum(max(1+(len(F)>1),(girth-abs(pos[a]-pos[b])+2)//2)
               for F,(a,b),k in W["ears"])

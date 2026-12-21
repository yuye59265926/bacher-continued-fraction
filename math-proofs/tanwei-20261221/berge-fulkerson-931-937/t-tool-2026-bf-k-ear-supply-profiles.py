"""A465: pure middle Kempe fragment profiles and physical active-foot cuts.
Use W=A464.build(n,E,left,i). No general BF decision, and a nonempty
profile intersection is only a relaxation. Python 3 standard library.
"""

def windows(W,side):
    """Split the fixed guard at the true middle P, retaining internal pieces."""
    if side not in ("L","R"):raise ValueError("invalid side")
    E=W["E"];n=W["n"];V,J=W[side];P=set(W["P"][1])
    C=tuple(j for j in J if j in P)
    assert all(W["left" if side=="L" else "right"][j]==0 for j in C)
    cap,=tuple(j for j in C if max(E[j])>=n)
    assert cap==J[0] or cap==J[-1]
    time=[k for k,j in enumerate(J) if j in P]
    R=[]
    for a,b in zip(time,time[1:]):
        F=tuple(J[a+1:b]);s=len(set(F)&W["S"]);u,v=V[a+1],V[b]
        assert s>=1 and len(F)==2*s-1
        R.append((tuple(sorted((u,v))),F,s))
    assert len(R)==len(C)-1
    return {"fragments":tuple(R),"internal":frozenset(C)-{cap},"cap":cap}

def profiles(F,upper):
    """Possible (number of complete ears, total retained-edge weight)."""
    T={(0,0)}
    for _,_,k in F:
        T.update((b+1,s+k) for b,s in tuple(T) if s+k<=upper)
    return T

def relax(X,Y,upper,*,cyclic5=True):
    """Order-independent profile relaxation. X,Y from windows, upper from #940.
    cyclic5=True assumes the original capped cubic graph has cyclic edge
    connectivity at least 5. A singleton survivor is different from zero.
    """
    if upper<0:raise ValueError("negative upper")
    a=len(X["internal"]);c=len(Y["internal"])
    A=profiles(X["fragments"],upper)&profiles(Y["fragments"],upper)
    if cyclic5:
        A={(b,d) for b,d in A if d<2 or a+c>=3*b-d+1}
    return frozenset(A)

def physical(W,X,Y,*,cyclic5=True):
    """When actual matching of feet is available, recover the exact common ears.
    Also return the real shell-release / shell-capture contact budget.
    """
    A={f:(F,k) for f,F,k in X["fragments"]}
    B={f:(F,k) for f,F,k in Y["fragments"]}
    assert len(A)==len(X["fragments"]) and len(B)==len(Y["fragments"])
    C=set(A)&set(B)
    for f in C:
        assert A[f][1]==B[f][1] and set(A[f][0])==set(B[f][0])
    hope={(f,k) for f,(_,k) in A.items() if f in C}
    assert hope=={(f,k) for _,f,k in W["ears"]}
    feet={u for f in C for u in f};E=W["E"];b=len(C);d=sum(k for _,k in hope)
    budgets=[]
    for D in (X,Y):
        a=len(D["internal"])
        z=int(bool(set(E[D["cap"]])&feet))
        j=sum(set(E[e])<=feet for e in D["internal"])
        assert b<=a and a>=2*b-z-j
        budgets.append((a,z,j))
    delta=None
    if d>=2:
        V={u for f in C for j in A[f][0] for u in E[j]}
        assert len(V)==2*d
        delta=sum((u in V)^(v in V) for u,v in E)
        if cyclic5:
            assert delta>=6
            assert sum(x[2] for x in budgets)<=d+b-3
    return (b,d),tuple(budgets),delta

def mixed_capacity(ledger,E,n):
    """(ordinary pure capacity, old major capacity, actual releases, mixed upper).
    Last term is no sharper when the exact ordinary history is already known.
    """
    B=C=R=0
    for e,J in enumerate(ledger):
        if max(E[e])>=n:continue
        B+=len(J["pure"]);C+=J["cap"];R+=len(J["fallen"])
    return B,C,R,B+C-R

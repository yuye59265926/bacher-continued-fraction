"""A466: shared physical-wire blockers for independent central Kempe phases.
Input W=A464.build(n,E,left,i). Requires A459 alongside this file.
Exact within this fixed central family only; no BF-menu decision.
"""
from pathlib import Path
from runpy import run_path
T=run_path(str(Path(__file__).with_name("t-tool-2026-bf-trajectory-spines.py")))

def reach(I,E,H,s):
    V={s};Q=[s];J=set()
    for v in Q:
        for e in I[v]:
            if e not in H:continue
            J.add(e)
            a,b=E[e];w=a+b-v
            if w not in V:V.add(w);Q.append(w)
    return frozenset(J),frozenset(V)

def frame(W):
    """Common exterior as physical wire components. A common used wire is bad."""
    P=set(W["P"][1]);K=W["K"];S=W["S"];E=W["E"];I=W["I"]
    Vary=P.union(*K)
    J=S|{e for e,x in enumerate(W["left"]) if x==0 and e not in Vary}
    wires=[];Todo=set(J)
    while Todo:
        e=min(Todo);A,V=reach(I,E,Todo,E[e][0])
        assert e in A
        Todo-=A
        if A&S:wires.append(tuple(sorted(A)))
    owner={e:j for j,A in enumerate(wires) for e in A if e in S}
    return dict(wires=tuple(wires),owner=owner,vary=Vary,exterior=J)

def portraits(W,side,F=None,*,max_switches=16):
    """One-side exhaustive footprints; drops switches outside the root union."""
    if side not in ("left","right"):raise ValueError("bad side")
    B=(side=="left");i=W["i"];E=W["E"];I=W["I"];n=W["n"];K=W["K"];S=W["S"]
    F=frame(W) if F is None else F
    src=W[side]
    H=F["exterior"]|set().union(*K)|{j for j in W["P"][1] if src[j]==0}
    root=n+(i+(3 if B else 0))%5
    A,_=reach(I,E,H,root)
    live=tuple(h for h,C in enumerate(K) if C&A)
    if max_switches is not None and len(live)>max_switches:
        raise ValueError("root-reachable switch cap exceeded; no decision")
    output=[]
    for m in range(1<<len(live)):
        idx=tuple(h for j,h in enumerate(live) if m>>j&1)
        changed=set().union(*(K[h] for h in idx));k=1 if B else 2
        d=tuple(k-x if j in changed else x for j,x in enumerate(src))
        P=T["turn"](n,E,d,i+(1 if B else 2),back=B,I=I)["companion"]
        J=frozenset(F["owner"][e] for e in P if e in S)
        output.append((idx,J))
    return live,tuple(output)

def minimal(A):
    D=[]
    for X in sorted(set(A),key=lambda x:(len(x),tuple(sorted(x)))):
        if not any(Y<=X for Y in D):D.append(X)
    return tuple(D)

def project(L,R):
    """Projection to actually shared candidates, then inclusion minimisation."""
    U=set().union(*L)&set().union(*R)
    return U,minimal(frozenset(a&U) for a in L),minimal(frozenset(a&U) for a in R)

def blockers_le2(A,U):
    """Certified minimal transversals of cardinality 1 or 2."""
    U=tuple(sorted(U))
    def hits(B):return all(not X.isdisjoint(B) for X in A)
    one={a for a in U if hits({a})}
    out=[(a,) for a in sorted(one)]
    out.extend((a,b) for i,a in enumerate(U) for b in U[i+1:]
               if a not in one and b not in one and hits({a,b}))
    return tuple(out)

def dual2(L,R):
    """Two signed blocker sets; complete when each minimal portrait family has ≤2 members."""
    U,A,B=project(L,R)
    X=blockers_le2(A,U);Y=blockers_le2(B,U)
    F=tuple(tuple(1+w for w in Q) for Q in X)+tuple(tuple(-1-w for w in Q) for Q in Y)
    return dict(shared=U,left=A,right=B,plus=X,minus=Y,clauses=F,
                complete=len(A)<=2 and len(B)<=2)

def contradiction(F):
    """Return two tagged implication paths, or None (only this width)."""
    J={}
    for C in F:
        a,b=C if len(C)==2 else C*2
        J.setdefault(-a,{})[b]=C;J.setdefault(-b,{})[a]=C
    def bfs(a,b):
        P={a:None};T=[a]
        for u in T:
            if u==b:
                Q=[]
                while P[u] is not None:
                    v=P[u];Q.append((v,u,J[v][u]));u=v
                return tuple(reversed(Q))
            for v in sorted(J.get(u,())):
                if v not in P:P[v]=u;T.append(v)
        return None
    for u in sorted(J):
        if u<=0:continue
        A=bfs(u,-u);B=bfs(-u,u)
        if A is not None and B is not None:return (u,A,B)
    return None

def verify_implication(F,Z):
    u,P,Q=Z
    for a,b,L in ((u,-u,P),(-u,u,Q)):
        for s,t,C in L:
            if s!=a or C not in F:return False
            x,y=C if len(C)==2 else C*2
            if (s,t) not in ((-x,y),(-y,x)):return False
            a=t
        if a!=b:return False
    return True

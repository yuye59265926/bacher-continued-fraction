
"""A475: compare protected exterior BF reconfiguration domains.
Dependency A474 (which loads A473). All state enumeration has an explicit cap;
a negative orbit assertion is valid only when closed=True.
"""
from pathlib import Path
from runpy import run_path
from itertools import combinations
B=run_path(str(Path(__file__).with_name("t-tool-2026-bf-exterior-cycle-domain.py")))
A=B["A"]

def closed_moves(E,F,protected,colors=tuple(range(6))):
    D=set(protected)
    for a,b in combinations(colors,2):
        for K,closed in B["two_color_components"](E,F,a,b):
            if closed and not D.intersection(K):
                yield (a,b,K)

def change(F,op):
    a,b,K=op;Q=list(F)
    for j in K:Q[j]^=(1<<a)|(1<<b)
    return tuple(Q)

def orbit(E,F,protected,colors=tuple(range(6)),limit=100000):
    """Enumerate a genuine closed-switch orbit (incomplete if cap exceeded)."""
    Q=[tuple(F)];history={Q[0]:None}
    for G in Q:
        for op in closed_moves(E,G,protected,colors):
            H=change(G,op)
            if H in history:continue
            history[H]=G,op;Q.append(H)
            if len(Q)>limit:return False,history
    return True,history

def neutral_factors(E,F,leaves,x,protected,limit=100000):
    """The neutral orbit is precisely the product of these two projected orbits."""
    p=A["check"](E,F,leaves)
    group=F[p[x]];protected=tuple(set(protected)|set(p));out=[]
    for g in (group,63^group):
        M=tuple(j for j in range(6) if g>>j&1)
        X=tuple(z&g for z in F)
        ok,V=orbit(E,X,protected,M,limit)
        out.append((g,ok,V))
    return tuple(out)

def static_domains(E,F,G,leaves,x,y,protected):
    p=A["check"](E,F,leaves);g=F[p[x]]
    return {(i,j):B["domain"](E,F,G,leaves,x,y,i,j,protected)
            for i in range(6) if g>>i&1 for j in range(6) if not(g>>j&1)}

def aggregate_graph(E,old,new):
    """Joint XOR decomposition and old-vs-aggregate path/forest certificate."""
    d=tuple((r^s)&1 for r,s in zip(old,new))
    C=A["circuits"](E,old);K=A["circuits"](E,d)
    H=[set() for _ in range(len(C)+len(K))];P={};single=True
    for i,(_,U) in enumerate(C):
        for j,(_,V) in enumerate(K):
            W=set(U)&set(V)
            if not W:continue
            P[i,j]=tuple(sorted(W))
            if not B["one_path"](E,W):single=False
            H[i].add(len(C)+j);H[len(C)+j].add(i)
    R=B["cluster"](H)
    sizes=tuple(len(P) for _,P in C+K)
    odd=tuple(sum(sizes[i]%2 for i in Q) for Q in R)
    ok=single and all(sum(len(H[i]) for i in Q)==2*(len(Q)-1) for Q in R)
    return dict(old_circuits=C,delta_circuits=K,contacts=P,components=R,
                odd_counts=odd,forest_path=ok,parity_ok=not any(x%2 for x in odd))

def coalition(E,F,G,leaves,x,y,ops,protected):
    """Check a choice of true commuting closed circles (disjoint color pairs, or same pair).
    Overlap of physical edges is allowed. Capacity is verified for each prefix.
    """
    p=A["check"](E,F,leaves);D=set(protected)|set(p);g=F[p[x]]
    possible=set(closed_moves(E,F,D));C=tuple(sorted((min(a,b),max(a,b),tuple(sorted(K))) for a,b,K in ops))
    if len(set(C))!=len(C):raise ValueError("duplicate component")
    for (a,b,K),(c,d,J) in combinations(C,2):
        if (a,b)!=(c,d) and ({a,b}&{c,d}):raise ValueError("palettes do not commute")
    if any(op not in possible for op in C):raise ValueError("not a true protected closed component")
    if any(bool(g>>a&1)==bool(g>>b&1) for a,b,K in C):
        raise ValueError("coalition is a collection of cross-group moves")
    Q=tuple(F);trace=[]
    old=A["exact"](E,F,G,leaves,x,y)
    if old["state"]=="capacity":raise ValueError("need an initially feasible cross capacity")
    for op in C:
        assert op in set(closed_moves(E,Q,D))
        Q=change(Q,op)
        z=A["exact"](E,Q,G,leaves,x,y)
        if z["state"]=="capacity":return dict(state="capacity",trace=tuple(trace),blocked=z)
        trace.append(z["state"])
    z=A["exact"](E,Q,G,leaves,x,y)
    agg=aggregate_graph(E,old["R"],z["R"])
    if agg["forest_path"] and agg["parity_ok"]:assert z["state"]=="good"
    if not agg["parity_ok"]:assert z["state"]=="odd"
    return dict(state=z["state"],trace=tuple(trace),aggregate=agg,new=Q,resolved=z)

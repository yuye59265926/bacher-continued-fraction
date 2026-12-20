"""Finite critical cores for the Jacobi floor problem of #561.

Input beta, (source,target,sigma) edges, interior rational t and rational
feasible floors x already divided by the destination mass. extract() returns
a neutral cycle, a directed bridge between signed endpoints, or None.
For an extracted core, polynomial() optionally uses SymPy for an exact
primitive threshold polynomial. The certificate and CLI are stdlib only
unless the CLI input requests "polynomial":true.
"""
from collections import deque
from fractions import Fraction as F
import json
import sys


def _f(x):
    if isinstance(x,float):raise TypeError("supply exact rationals")
    return F(x)


def _adj(n,E,ids):
    A=[[] for _ in range(n)]
    for e in ids:A[E[e][0]].append(e)
    return A


def _scc(n,E,ids):
    A=_adj(n,E,ids)
    rev=[[] for _ in range(n)]
    for e in ids:
        i,j,s=E[e];rev[j].append(i)
    seen=set();order=[]
    for k in range(n):
        if k in seen:continue
        seen.add(k);todo=[(k,iter(A[k]))]
        while todo:
            i,it=todo[-1];e=next(it,None)
            if e is None:
                order.append(i);todo.pop()
            else:
                j=E[e][1]
                if j not in seen:seen.add(j);todo.append((j,iter(A[j])))
    seen.clear();groups=[]
    for k in reversed(order):
        if k in seen:continue
        seen.add(k);todo=[k];S=[]
        while todo:
            i=todo.pop();S.append(i)
            for j in rev[i]:
                if j not in seen:seen.add(j);todo.append(j)
        groups.append(S)
    return groups


def _simple_positive(E,g,w):
    start=E[w[0]][0];V=[start];pos={start:0};stack=[]
    for e in w:
        j=E[e][1]
        if j in pos:
            k=pos[j];C=stack[k:]+[e];p=F(1)
            for f in C:p*=g[f]
            if p>1:return C
            for a in V[k+1:]:del pos[a]
            V=V[:k+1];stack=stack[:k]
        else:
            pos[j]=len(V);V.append(j);stack.append(e)
    raise ArithmeticError("improved length-n walk lacked a positive cycle")


def _gain_cycle(S,E,ids,g):
    """Multiplicative Bellman-Ford: return >1 cycle, or exact potential."""
    d={i:F(1) for i in S};paths={i:None for i in S}
    for _ in range(len(S)):
        nxt=d.copy();trace=paths.copy();which=None
        for e in ids:
            i,j,_=E[e];v=d[i]*g[e]
            if v>nxt[j]:nxt[j]=v;trace[j]=(e,paths[i]);which=j
        if which is None:return None,d
        d,paths=nxt,trace
    p=paths[which];w=[]
    while p is not None:
        e,p=p;w.append(e)
    return _simple_positive(E,g,w[::-1]),None


def _path(E,A,sources,targets):
    """BFS; terminal labels remain separate from predecessor edges."""
    todo=deque(sources);par={i:None for i in sources}
    while todo:
        i=todo.popleft()
        if i in targets:
            w=[];j=i
            while par[j] is not None:
                e=par[j];w.append(e);j=E[e][0]
            return sources[j],targets[i],w[::-1],j,i
        for e in A[i]:
            j=E[e][1]
            if j not in par:par[j]=e;todo.append(j)
    return None


def _neutral(n,E,ids,g,pot):
    tight=[e for e in ids if pot[E[e][1]]==g[e]*pot[E[e][0]]]
    for comp in _scc(n,E,tight):
        if len(comp)>1:
            S=set(comp)
            e=next(e for e in tight if E[e][0] in S and E[e][1] in S)
            i,j,_=E[e]
            bridge=_path(E,_adj(n,E,tight),{j:None},{i:None})
            return [e]+bridge[2]
    return next(([e] for e in tight if E[e][0]==E[e][1]),None)


def extract(beta,edges,t,x):
    B=tuple(map(_f,beta));n=len(B);t=_f(t);x=tuple(map(_f,x))
    E=tuple((i,j,_f(s)) for i,j,s in edges)
    if not 0<t<1 or len(x)!=n or not n:
        raise ValueError("need nonempty graph, interior t and one floor/state")
    if any(not 0<=u<=b-t for b,u in zip(B,x)):
        raise ValueError("invalid vertex floor")
    active=[];gain={}
    for e,(i,j,s) in enumerate(E):
        if not (isinstance(i,int) and isinstance(j,int) and
                0<=i<n and 0<=j<n and 0<s<=B[j]):
            raise ValueError("invalid edge")
        product=x[i]*(B[j]-s-t-x[j])
        if product<t*s:raise ValueError("invalid edge floor")
        if product==t*s:
            active.append(e);gain[e]=t*s/(x[i]*x[i])
    S={i:{"type":"cap","vertex":i} for i in range(n) if x[i]==B[i]-t}
    T={i:{"type":"zero","vertex":i} for i in range(n) if not x[i]}
    adj=_adj(n,E,active)
    groups=_scc(n,E,active)
    owner={i:k for k,g in enumerate(groups) for i in g}
    blocks=[[] for _ in groups]
    for e in active:
        i,j,_=E[e]
        if owner[i]==owner[j]:blocks[owner[i]].append(e)
    for C,ids in zip(groups,blocks):
        if not ids:continue
        inv={e:1/gain[e] for e in ids}
        high,dp=_gain_cycle(C,E,ids,gain)
        low,dm=_gain_cycle(C,E,ids,inv)
        if high is None or low is None:
            neutral=_neutral(n,E,ids,gain,dp) if high is None else _neutral(n,E,ids,inv,dm)
            if neutral is not None:return dict(kind="neutral",cycle=neutral)
        for cyc,where,label in [(low,S,"low"),(high,T,"high")]:
            if cyc is not None:
                for e in cyc:where[E[e][0]]={"type":label,"cycle":cyc}
    w=_path(E,adj,S,T)
    if w is None:return None
    a,b,path,i,j=w
    def rotate(a,i):
        if "cycle" not in a:return a
        C=a["cycle"];k=next(k for k,e in enumerate(C) if E[e][0]==i)
        return dict(type=a["type"],cycle=C[k:]+C[:k],vertex=i)
    return dict(kind="bridge",source=rotate(a,i),sink=rotate(b,j),path=path)


def edges_of(core):
    if core is None:return set()
    if core["kind"]=="neutral":return set(core["cycle"])
    return set(core["path"]+core["source"].get("cycle",[])+core["sink"].get("cycle",[]))


def polynomial(beta,edges,core):
    """Optional SymPy. Candidate polynomial; extraneous roots may remain."""
    import sympy as S
    B=tuple(map(_f,beta));E=tuple((i,j,_f(s)) for i,j,s in edges)
    t,y=S.symbols("t y")
    def matrix(w):
        M=S.eye(2)
        for e in w:
            i,j,s=E[e]
            M=S.Matrix([[B[j]-s-t,-t*s],[1,0]])*M
        return M.applyfunc(S.expand)
    def fixed(w):
        M=matrix(w)
        return S.expand(M[1,0]*y*y+(M[1,1]-M[0,0])*y-M[0,1])
    if core["kind"]=="neutral":
        M=matrix(core["cycle"])
        R=S.expand(S.trace(M)**2-4*M.det())
    else:
        u,v=core["source"],core["sink"]
        P=y-(B[u["vertex"]]-t) if u["type"]=="cap" else fixed(u["cycle"])
        N=matrix(core["path"]);a=N[0,0]*y+N[0,1];b=N[1,0]*y+N[1,1]
        if v["type"]=="zero":Q=a
        else:
            H=S.Poly(fixed(v["cycle"]),y)
            Q=sum(H.nth(j)*a**j*b**(2-j) for j in range(3))
        P,Q=(S.Poly(z,y,t,domain=S.QQ) for z in (P,Q))
        G=S.gcd(P,Q);P=P.exquo(G);Q=Q.exquo(G)
        R=S.resultant(P.as_expr(),Q.as_expr(),y)
    P0=S.Poly(R,t,domain=S.QQ)
    if P0.is_zero or P0.degree()<1:raise ValueError("invalid/nonisolating core")
    _,P0=P0.sqf_part().clear_denoms(convert=True)
    return [int(c) for c in P0.all_coeffs()]


def _cli():
    x=json.load(sys.stdin)
    B,E=x["beta"],x["edges"];core=extract(B,E,x["t"],x["x"])
    out={"core":core,"edges":sorted(edges_of(core))}
    if core and x.get("polynomial"):out["polynomial"]=polynomial(B,E,core)
    print(json.dumps(out))


if __name__=="__main__":
    _cli()

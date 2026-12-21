"""A458: post-open Kempe splice relays for a cubic five-pole.

Input is a real proper 3-edge-colouring; terminals in increasing leaf order
have colours 1,2,0,0,0. The cap internal order is 0,2,4,1,3. A stable base
pairs 0-2 and 1-4. Lists of shared edges are MULTIgraph links.

On an ambient forest this solves the fixed-seed major palette exactly, with
the minimum number of optional cycles. On a cyclic component 'undecided'
does not rule out a repair. 'disconnected' is exact for this fixed palette.
See #935 for proofs and one-cycle criteria.
"""
from collections import defaultdict

def _parts(E, F):
    F=set(F)
    I=defaultdict(list)
    for j in F:
        for v in E[j]: I[v].append(j)
    R=set(F); ans=[]
    for j in sorted(F):
        if j not in R:continue
        S={j}; Q=[j]; R.remove(j)
        for k in Q:
            for v in E[k]:
                for h in I[v]:
                    if h in R:
                        R.remove(h); Q.append(h); S.add(h)
        ans.append(frozenset(S))
    return tuple(ans)

def _ends(E,S,n):
    return tuple(sorted(v for e in S for v in E[e] if v>=n))

def compile_relay(n,E,c):
    inc=[set() for _ in range(n)]
    port={}
    if n<1 or len(E)!=len(c): raise ValueError("invalid size")
    for j,((u,v),k) in enumerate(zip(E,c)):
        if min(u,v)<0 or min(u,v)>=n or u==v or k not in (0,1,2):
            raise ValueError("invalid edge")
        for w in (u,v):
            if w<n:
                if k in inc[w]:raise ValueError("not a proper seed")
                inc[w].add(k)
            else:
                if w in port:raise ValueError("duplicate terminal")
                port[w]=j
    if not all(len(q)==3 for q in inc):raise ValueError("not a cubic pole")
    L=tuple(sorted(port))
    if len(L)!=5 or tuple(c[port[x]] for x in L)!=(1,2,0,0,0):
        raise ValueError("incorrect five-port colours")
    roots=(((L[0],L[2]),(L[3],L[4])),((L[1],L[4]),(L[2],L[3])))
    open_parts=[]; optional=[]
    for kind,pattern in zip((1,2),roots):
        all_parts=_parts(E, (j for j,k in enumerate(c) if k in (0,kind)))
        T={}
        for s in all_parts:
            z=_ends(E,s,n)
            if z: T[z]=s
            else: optional.append((kind,s))
        if set(T)!=set(pattern):raise ValueError("unexpected open pairing")
        open_parts.append(T[pattern[0]])
    P,Q=open_parts
    if not P&Q:raise ValueError("expected intersecting root paths")
    base=_parts(E,P^Q)
    pair=tuple(sorted(z for s in base if (z:=_ends(E,s,n))))
    if pair!=tuple(sorted((roots[0][0],roots[1][0]))):
        return {"state":"open","roots":(P,Q),"pair":pair}
    marks=tuple(next(i for i,s in enumerate(base) if _ends(E,s,n)==q)
                for q in (roots[0][0],roots[1][0]))
    owner={}; links=[]
    for i,s in enumerate(base+tuple(v for _,v in optional)):
        for j in sorted(s):
            if j in owner:
                assert c[j]==0
                links.append((owner[j],i,j))
            else:owner[j]=i
    return {"state":"stable","base":base,"optional":tuple(optional),
            "marks":marks,"links":tuple(links),"roots":(P,Q),"pair":pair}

def projection(R,S):
    """Connected marked component with optional local indices S."""
    b=len(R["base"]); k=len(R["optional"])
    S=frozenset(S)
    if any(j<0 or j>=k for j in S):raise ValueError("invalid cycle number")
    active=set(range(b))|{b+j for j in S}
    x,y=R["marks"]; G={j:[] for j in active}
    for a,h,e in R["links"]:
        if a in active and h in active:
            G[a].append((h,e));G[h].append((a,e))
    prev={x:None}; todo=[x]
    for a in todo:
        for h,_ in G[a]:
            if h not in prev:prev[h]=a;todo.append(h)
    if y not in prev:return {"connected":False,"vertices":tuple(todo)}
    path=[y]
    while prev[path[-1]] is not None:path.append(prev[path[-1]])
    contacts=tuple((a,h,e) for a,h,e in R["links"] if a in prev and h in prev)
    return {"connected":True,"vertices":tuple(todo),"path":tuple(reversed(path)),
            "rank":len(contacts)+1-len(todo),"contacts":contacts}

def actual_pairing(n,E,R,S):
    P,Q=map(set,R["roots"])
    for j in S:
        k,C=R["optional"][j];(P if k==1 else Q).update(C)
    return tuple(sorted(z for s in _parts(E,P^Q) if (z:=_ends(E,s,n))))

def find_relay(n,E,c):
    """Fast exact ambient forest case; otherwise test one shortest-hop path."""
    R=compile_relay(n,E,c)
    if R["state"]=="open":return {"status":"open","cycles":(),"relay":R}
    b=len(R["base"])
    T=projection(R,range(len(R["optional"])))
    if not T["connected"]:
        return {"status":"disconnected","relay":R,"ambient":T}
    S=tuple(i-b for i in T["path"] if i>=b)
    W=projection(R,S)
    if not W["rank"]:status="forest"
    elif actual_pairing(n,E,R,S)!=R["pair"]:status="ordered"
    else:status="undecided"
    return {"status":status,"cycles":S,"relay":R,"ambient":T,"selected":W}

def bf_labels(n,E,c,R,S):
    """Return genuine left-edge two-row masks or None (stable activation)."""
    L=tuple(sorted(v for e in E for v in e if v>=n))
    P,Q=map(set,R["roots"])
    for j in S:
        k,C=R["optional"][j];(P if k==1 else Q).update(C)
    C=next(s for s in _parts(E,P^Q) if L[0] in _ends(E,s,n))
    if L[2] in _ends(E,C,n):return None
    ans=[]
    for j,k in enumerate(c):
        a=(1-k if j in P else k)
        b=(2-k if j in Q else k)
        ans.append(((1<<a)|(1<<(3+b)))^(9 if j in C else 0))
    return tuple(ans)

def relay_kernel(R):
    """Prune unmarked leaves and suppress unmarked degree-two runs.
    Returns None iff the marks are already disconnected in the full graph.
    Branches and runs retain original node/contact identifiers. In a run,
    only its *interior* vertices are recorded. Multiedges are never merged.
    """
    b=len(R["base"]); k=len(R["optional"]); x,y=R["marks"]
    all_component=projection(R,range(k))
    if not all_component["connected"]:return None
    active=set(all_component["vertices"])
    G={v:{} for v in active}
    for u,v,j in all_component["contacts"]:
        G[u][j]=v;G[v][j]=u
    Q=[v for v in sorted(active) if v not in (x,y) and len(G[v])<2]
    pruned=set()
    for v in Q:
        if v in pruned or len(G[v])>=2:continue
        pruned.add(v)
        for j,u in tuple(G[v].items()):
            del G[u][j]
            if u not in (x,y) and len(G[u])<2:Q.append(u)
        G[v].clear()
    active-=pruned
    branch={v for v in active if len(G[v])!=2 or v in (x,y)}
    runs=[]; used=set()
    for u in sorted(branch):
        for j,v in sorted(G[u].items()):
            if j in used:continue
            mid=[]; path=[j]; used.add(j)
            while v not in branch:
                mid.append(v)
                j0,=tuple(e for e in G[v] if e!=path[-1])
                used.add(j0);path.append(j0);v=G[v][j0]
            runs.append((u,v,tuple(mid),tuple(path)))
    rank=all_component["rank"]
    assert len(runs)==len(branch)+rank-1 and len(runs)<=3*rank+1
    assert len(branch)<=2*rank+2
    return {"rank":rank,"marks":(x,y),"branch":tuple(sorted(branch)),
            "runs":tuple(runs),"pruned":tuple(sorted(pruned)),
            "outside":tuple(sorted(set(range(b+k))-active-pruned))}

def representative_activations(R,K):
    """Generate a representative no dearer than each routing-equivalent choice."""
    from itertools import product
    b=len(R["base"])
    gate=tuple(i for i in K["branch"] if i>=b)
    blocks=tuple((u,v,tuple(i for i in T if i>=b)) for u,v,T,_ in K["runs"])
    for G in product((0,1),repeat=len(gate)):
        on={u for u,p in zip(gate,G) if p}
        use=[T for u,v,T in blocks if T and (u<b or u in on) and (v<b or v in on)]
        for s in product((0,1),repeat=len(use)):
            yield tuple(sorted(i-b for i in on.union(
                i for p,T in zip(s,use) if p for i in T)))

def exact_relay(n,E,c):
    """Find a fewest-cycles valid cap repair in the fixed-seed major palette.
    Returns cycles=None exactly when this palette cannot repair. A cycle
    activated with two major labels in an arbitrary feasible palette can be
    reset to zero, so the objective counts 0/1 switches after this reduction.
    """
    R=compile_relay(n,E,c)
    if R["state"]=="open":
        return {"cycles":(),"relay":R,"kernel":None,"states":1,"labels":bf_labels(n,E,c,R,())}
    K=relay_kernel(R)
    if K is None:
        return {"cycles":None,"relay":R,"kernel":None,"states":0,"labels":None}
    winner=None;labels=None;states=0
    for S in representative_activations(R,K):
        states+=1
        if winner is not None and len(S)>=len(winner):continue
        if not projection(R,S)["connected"]:continue
        w=bf_labels(n,E,c,R,S)
        if w is not None: winner=S;labels=w
    assert states<=1<<(5*K["rank"]+1)
    return {"cycles":winner,"relay":R,"kernel":K,"states":states,"labels":labels}

def minimum_pairings(n,E,c):
    """For a stable seed, return a smallest activation per actual endpoint pairing.
    This is the two-root routing menu, not the complete 56-type BF menu.
    """
    R=compile_relay(n,E,c)
    if R["state"]!="stable":raise ValueError("this interface needs a stable base")
    K=relay_kernel(R)
    ans={R["pair"]:()}
    if K is not None:
        for S in representative_activations(R,K):
            q=actual_pairing(n,E,R,S)
            if q not in ans or len(S)<len(ans[q]):ans[q]=S
    return ans

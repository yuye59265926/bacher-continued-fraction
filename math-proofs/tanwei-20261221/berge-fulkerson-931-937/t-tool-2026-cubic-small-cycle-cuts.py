"""Graph-specific exact sparse cut search; benign graph-combinatorics tool.
No general syndrome-decoding interface. By default list cycle-separating
cuts of size at most five, with optional exclusion of an isolated pentagon.
Vertices are 0..n-1; finite connected cubic graph by default. Parallel edge
IDs work. For simplicity loops not supported.
"""
from collections import defaultdict
from itertools import combinations
def cutspaces(n,E):
    adj=[[] for _ in range(n)]
    for i,(u,v) in enumerate(E):
        if not 0<=min(u,v)<max(u,v)<n:
            raise ValueError("require loopless multigraph on 0..n-1")
        adj[u].append((v,i));adj[v].append((u,i))
    par=[-2]*n;par[0]=-1;ht=[0]*n;pedge=[-1]*n;tree=set();order=[0]
    for u in order:
        for v,e in adj[u]:
            if par[v]==-2:
                par[v]=u;ht[v]=ht[u]+1;pedge[v]=e;tree.add(e);order.append(v)
    if len(order)!=n:raise ValueError("connected graph required")
    s=[0]*len(E)
    j=0
    for i,(u,v) in enumerate(E):
        if i in tree:continue
        b=1<<j;j+=1;s[i]=b
        while u!=v:
            if ht[u]<ht[v]:u,v=v,u
            s[pedge[u]]|=b;u=par[u]
    return s,tuple(order),tuple(par),tuple(pedge)

def small_cuts(n,E,*,lo=1,hi=5):
    """Yield each cut-edge ID tuple and canonical side not containing vertex 0.
    Lists all nonempty cutsets that are actual deltas, not arbitrary deletions.
    Bound <=5. Uses O(m^2) pair table and O(m^3 + collision work) time for the
    weighted-index search, before materializing and checking the shores.
    """
    if not 1<=lo<=hi<=5:raise ValueError("1 <= lo <= hi <= 5")
    s,order,par,pe=cutspaces(n,E); I=range(len(E))
    for k in range(lo,hi+1):
        a=k//2;b=k-a
        tab=defaultdict(list)
        for X in combinations(I,a):
            q=0
            for i in X:q^=s[i]
            tab[q].append(X)
        for Y in combinations(I,b):
            q=0
            for i in Y:q^=s[i]
            for X in tab.get(q,()):
                if X and X[-1]>=Y[0]:continue
                Z=X+Y;zt=set(Z);color=[0]*n
                for u in order[1:]:color[u]=color[par[u]]^(pe[u] in zt)
                yield Z,frozenset(i for i in range(n) if color[i])

def cyclic_cubic_cuts(n,E,*,lo=1,hi=5,nonpentagonal=False):
    """Only cubic simple graphs of girth at least five. Neither tests nor
    assumes cyclic connectivity >=5. Both sides of a yielded cut contain
    a cycle. nonpentagonal excludes any cut with a single pentagon shore."""
    if not all(1<=n and 0<=min(u,v)<max(u,v)<n for u,v in E):raise ValueError
    A=[set() for _ in range(n)]
    for u,v in E:A[u].add(v);A[v].add(u)
    if not all(len(r)==3 for r in A) or len(E)!=3*n//2 or 2*len(E)!=3*n:raise ValueError
    if any(A[u]&A[v] for u,v in E) or any(len(A[u]&A[v])>1 for u,v in combinations(range(n),2)):raise ValueError
    for J,S in small_cuts(n,E,lo=lo,hi=hi):
        l=min(len(S),n-len(S))
        if l>=5 and (not nonpentagonal or l>5):yield J,S


def cycle_signature(menu):
    """Validate a singleton-pair menu C_k plus isolated ports, k=3,4,5."""
    adj=[set() for _ in range(5)]
    for a,b in menu:
        if not 0<=min(a,b)<max(a,b)<5: raise ValueError("invalid port pair")
        adj[a].add(b);adj[b].add(a)
    active=tuple(i for i,A in enumerate(adj) if A)
    if len(active) not in (3,4,5) or any(len(adj[i])!=2 for i in active):
        raise ValueError("expected a simple cycle plus isolated ports")
    return adj,active

def routes(menu, labels, first, second):
    """Ordinary three-colour open path pairs, uniquely forced for a C_k menu.
    Each port has one label. This is not a BF route inference.
    """
    adj,_=cycle_signature(menu)
    if set(labels)!={0,1,2} or len(labels)!=5 or first==second or not {first,second}<={0,1,2}:
        raise ValueError("invalid ordinary three-colour boundary")
    counts=[labels.count(k) for k in range(3)]
    if sorted(counts)!=[1,1,3]:raise ValueError("invalid ordinary boundary parity")
    m=counts.index(3)
    lon=[i for i,c in enumerate(labels) if c!=m]
    if lon[1] not in adj[lon[0]]:raise ValueError("boundary outside menu")
    if m not in (first,second):return (tuple(lon),)
    x=labels.index(second if first==m else first)
    y=next(i for i in lon if i!=x)
    z=next(iter(adj[y]-{x}))
    rest=tuple(i for i,c in enumerate(labels) if c==m and i!=z)
    return tuple(sorted((tuple(sorted((x,z))),rest)))

def acyclic_lift(n,E,menu,port_masks,proper_witness):
    """Lift the complete BF boundary of the C3 or C4 acyclic cap to a
    five-pole with those ordinary types. Last five edges are stubs in order.
    proper_witness(x,y) returns a legitimate ordinary edge colouring with
    lone label 1 at x, lone label 2 at y, and label 0 elsewhere on the stubs.
    Witness is checked independent of its implementation. Return the masks
    on the original pole, or raise on invalid input. C5 star NOT covered.
    """
    adj,active=cycle_signature(menu)
    if len(active)==5:raise ValueError("C5 requires an independent star check")
    if len(port_masks)!=5 or any(m<0 or m>=64 or m.bit_count()!=2 for m in port_masks):
        raise ValueError("five two-colour masks required")
    incidence=[[] for _ in range(n+5)]
    for i,(u,v) in enumerate(E):
        if not (0<=min(u,v)<n and min(u,v)<max(u,v)<n+5):raise ValueError
        incidence[u].append(i);incidence[v].append(i)
    if any(len(x)!=3 for x in incidence[:n]) or any(incidence[n+i]!=[len(E)-5+i] for i in range(5)):
        raise ValueError("invalid cubic pole")
    supp=[tuple(i for i,m in enumerate(port_masks) if m>>r&1) for r in range(6)]
    majors=[i for i,x in enumerate(supp) if len(x)==3]
    if len(majors)!=2 or any(len(x) not in (1,3) for x in supp):
        raise ValueError("the acyclic cap types have two three-port rows")
    remaining={i:[r for r,x in enumerate(supp) if x==(i,)] for i in range(5)}
    out=[0]*len(E)
    for r in majors:
        x,y=[i for i in range(5) if i not in supp[r]]
        if y not in adj[x]:raise ValueError("not a cap type")
        a,b=remaining[x].pop(),remaining[y].pop()
        c=proper_witness(x,y)
        if c is None or len(c)!=len(E):raise ValueError("missing ordinary witness")
        if tuple(c[-5:])!=tuple(1 if i==x else 2 if i==y else 0 for i in range(5)):
            raise ValueError("witness has wrong singleton colours")
        if any({c[i] for i in p}!={0,1,2} for p in incidence[:n]):
            raise ValueError("invalid ordinary witness")
        for i,k in enumerate(c):out[i]|=1<<(r,a,b)[k]
    assert tuple(out[-5:])==tuple(port_masks)
    assert all(x.bit_count()==2 for x in out)
    return tuple(out)

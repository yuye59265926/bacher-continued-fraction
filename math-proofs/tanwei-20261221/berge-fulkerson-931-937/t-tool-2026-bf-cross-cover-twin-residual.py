
"""A473: Cross two actual BF covers of the same five-pole by their singleton twins.

Edge labels are masks on six colors.  All leaves and edge tuples are physical.
Input cover witnesses are verified independently of any search.  No solver.
"""
from itertools import combinations
from collections import defaultdict

def check(E,Z,leaves):
    if len(set(E))!=len(E) or len(E)!=len(Z) or len(leaves)!=5 or len(set(leaves))!=5:raise ValueError
    V=defaultdict(list)
    for (u,v),z in zip(E,Z):
        if not 0<=u<v or not 0<=z<64 or z.bit_count()!=2:raise ValueError
        V[u].append(z);V[v].append(z)
    if not set(leaves)<=V.keys():raise ValueError
    for u,L in V.items():
        if u in leaves:
            if len(L)!=1:raise ValueError("five true leaves required")
        elif len(L)!=3 or any(a&b for a,b in combinations(L,2)):raise ValueError("not an actual BF cover")
    return tuple(next(i for i,e in enumerate(E) if u in e) for u in leaves)

def singleton(E,Z,leaves,x):
    p=check(E,Z,leaves);t=Z[p[x]]
    if any(t&Z[i] for i in p if i!=p[x]):raise ValueError("need two singleton rows at chosen leaf")
    return tuple((t&z).bit_count() for z in Z)

def circuits(E,w):
    I=defaultdict(list)
    for i,(u,v) in enumerate(E):
        if w[i]==1:I[u].append((v,i));I[v].append((u,i))
    if any(len(V)!=2 for V in I.values()):raise ValueError("singleton phases require (possibly doubled) cycles")
    S=set(I);out=[]
    while S:
        a=min(S);S.remove(a);path=[a];R=[];u=a;prev=-1
        while True:
            v,j=next((v,j) for v,j in I[u] if j!=prev)
            R.append(j)
            if v==a:break
            if v not in S:raise ValueError
            path.append(v);S.remove(v);prev,u=j,v
        out.append((tuple(path),tuple(R)))
    return tuple(out)

def exact(E,Z,W,leaves,x,y):
    """x,y are 0-based cap positions. For compatibility with the real cap they must be adjacent."""
    if not (0<=x<5 and 0<=y<5 and x!=y):raise ValueError("two distinct leaves required")
    A=singleton(E,Z,leaves,x);B=singleton(E,W,leaves,y)
    bad=tuple(e for e,a,b in zip(E,A,B) if a+b>2)
    if bad:return dict(state='capacity',witness=bad,A=A,B=B)
    R=tuple(2-a-b for a,b in zip(A,B));C=circuits(E,R)
    O=tuple(v for v,_ in C if len(v)%2)
    if O:return dict(state='odd',witness=O,A=A,B=B,R=R,cycles=C)
    p=check(E,Z,leaves)
    aa=tuple(c for c in range(6) if Z[p[x]]>>c&1)
    bb=tuple(c for c in range(6) if W[p[y]]>>c&1)
    # Keep the original four actual matching rows, only renaming their colors.
    out=[sum(1<<i for i,c in enumerate(aa) if z>>c&1)
         |sum(1<<(i+2) for i,c in enumerate(bb) if w>>c&1)
         for z,w in zip(Z,W)]
    for i,k in enumerate(R):
        if k==2:out[i]|=48
    for V,P in C:
        for j,e in enumerate(P):out[e]|=1<<(4+(j%2))
    out=tuple(out);check(E,out,leaves)
    return dict(state='good',labels=out,A=A,B=B,R=R,cycles=C)

def no_double_test(E,Z,W,leaves,x,y):
    """For internally un-doubled selected factors, just test the two feet on one residual cycle."""
    if not (0<=x<5 and 0<=y<5 and x!=y):raise ValueError("two distinct leaves required")
    A=singleton(E,Z,leaves,x);B=singleton(E,W,leaves,y)
    L=set(leaves)
    if any(max(a,b)>1 for e,a,b in zip(E,A,B) if not L.intersection(e)):raise ValueError("input factor doubles")
    u,v=(next(q for e in E if leaves[j] in e for q in e if q!=leaves[j]) for j in (x,y))
    if u==v:return True
    C=circuits(E,tuple(2-a-b for a,b in zip(A,B)))
    return any(u in V and v in V for V,_ in C)

def obstruction(E,Z,leaves,x,y):
    """Sound degree-bound obstruction to keeping the x-twin while choosing any y-twin.

    A returned contradiction rules out *even fractional* residual capacity for B
    with one double y stub. None is inconclusive, including for true integrality.
    """
    if not (0<=x<5 and 0<=y<5 and x!=y):raise ValueError
    p=check(E,Z,leaves);A=singleton(E,Z,leaves,x)
    low=[0]*len(E);high=[2-a for a in A];log=[]
    for j,i in enumerate(p):
        z=2*(j==y);low[i]=z
        if z>high[i]:return dict(kind='stub',edge=i,low=tuple(low),high=tuple(high),trace=())
        high[i]=z
    global_edges=defaultdict(list)
    for j,e in enumerate(E):
        for v in e:
            if v not in leaves:global_edges[v].append(j)
    while True:
        changed=False
        for v,J in sorted(global_edges.items()):
            for e in J:
                l=sum(low[j] for j in J);h=sum(high[j] for j in J)
                if not l<=2<=h:
                    return dict(kind='vertex',vertex=v,low=tuple(low),high=tuple(high),trace=tuple(log))
                a=max(low[e],2-h+high[e]);b=min(high[e],2-l+low[e])
                if (a,b)!=(low[e],high[e]):
                    log.append((v,e,a,b));low[e]=a;high[e]=b;changed=True
        if not changed:return None

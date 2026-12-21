
"""A471. Exact fixed-boundary BF gluing, and worst-case exterior path-switch plans.

Cubic multipoles with ordinary edges and stubs, no isolated bare wires for
matching_rows. Boundary vertices are leaves n..n+r-1. A row is a bitmask
of the stubs used by one of six perfect matchings. Strategies never assume an
arbitrary boundary route is physically realizable: they cover *all* candidates.
"""
from itertools import combinations
from functools import lru_cache

def matchings(Q):
    if not Q:yield ();return
    u,*Q=Q
    for v in Q:
        for R in matchings(tuple(x for x in Q if x!=v)):
            yield ((u,v),)+R

def matching_rows(n,E,r):
    I=[[] for _ in range(n+r)]
    for j,(u,v) in enumerate(E):
        if not 0<=u<v<n+r or u>=n:raise ValueError("physical edges or stubs required")
        I[u].append((j,v))
        I[v].append((j,u))
    if list(map(len,I))!=[3]*n+[1]*r:raise ValueError("bad cubic pole degrees")
    def rec(S,F,P):
        if not S:yield F,P;return
        b=S&-S;u=b.bit_length()-1;S-=b
        for e,v in I[u]:
            if v>=n:yield from rec(S,F|(1<<e),P|(1<<(v-n)))
            elif S>>v&1:yield from rec(S^(1<<v),F|(1<<e),P)
    return tuple(rec((1<<n)-1,0,0))

def check_cover(n,E,r,P,F):
    """Verify six literal row matchings and edge multiplicity independently."""
    if len(P)!=6 or len(F)!=6:return False
    K=[0]*len(E)
    for t,U in zip(P,F):
        D=[0]*(n+r)
        for e,(u,v) in enumerate(E):
            if U>>e&1:D[u]+=1;D[v]+=1;K[e]+=1
        if D!=[1]*n+[(t>>i)&1 for i in range(r)] or U>>len(E):return False
    return K==[2]*len(E)

def fixed(n,E,r):
    """Build an exact cached oracle P -> six physical matchings, or None."""
    F=matching_rows(n,E,r)
    Q=(1<<len(E))-1
    V={}
    for w,s in F:V.setdefault(s,[]).append(w)
    @lru_cache(None)
    def query(P):
        if len(P)!=6 or any(x not in V for x in P):return None
        R=tuple(sorted(range(6),key=lambda j:(len(V[P[j]]),P[j],j)))
        opts=tuple(V[P[j]] for j in R)
        or1=[0]*7;or2=[0]*7
        for j in range(5,-1,-1):
            X=0
            for w in opts[j]:X|=w
            or2[j]=or2[j+1]|(or1[j+1]&X)
            or1[j]=or1[j+1]|X
        def f(j,U,D,run):
            if (Q^U)&~or2[j] or (Q^D)&~or1[j]:return None
            if j==6:return run
            t=run[-1] if j and P[R[j]]==P[R[j-1]] else -1
            for w in opts[j]:
                if w<t or w&D:continue
                Y=f(j+1,U|w,D|(U&w),run+(w,))
                if Y is not None:return Y
            return None
        Z=f(0,0,0,())
        if Z is None:return None
        ans=tuple(v for _,v in sorted(zip(R,Z)))
        assert check_cover(n,E,r,P,ans)
        return ans
    return query

def change(P,a,b,u,v):
    R=tuple(x for j,x in enumerate(P) if j not in (a,b));z=(1<<u)|(1<<v)
    return tuple(sorted(R+(P[a]^z,P[b]^z)))

@lru_cache(None)
def transitions(P,r):
    F=[]
    for a,b in combinations(range(6),2):
        K=tuple(i for i in range(r) if (P[a]^P[b])>>i&1)
        if len(K)<4:continue
        O=[]
        for Q in matchings(K):
            S={}
            for u,v in Q:
                V=change(P,a,b,u,v)
                if V!=P:S.setdefault(V,(u,v))
            if not S:
                O=[];break
            O.append((Q,tuple(sorted(S.items()))))
        if O:F.append(((a,b),tuple(O)))
    return tuple(F)

def plan(P,recognize,r,d):
    """Adversarial-route conditional tree; select a palette, observe its real route, then switch."""
    @lru_cache(None)
    def go(P,d):
        q=recognize(P)
        if q is not None:return ('pair',P,q)
        if d<1:return None
        for ab,pairs in transitions(P,r):
            Q=[]
            for r0,V in pairs:
                m=None
                for p0,uv in V:
                    sub=go(p0,d-1)
                    if sub is not None:
                        m=(r0,uv,sub);break
                if m is None:break
                Q.append(m)
            else:return ('choose',P,ab,tuple(Q))
    return go(P,d)

def audit(tree,n,E,r,P,d):
    # Independent of the optimizer's pruning: check every route branch and literal matching leaf.
    if tree is None or tree[1]!=P:return False
    if tree[0]=='pair':return check_cover(n,E,r,P,tree[2])
    if tree[0]!='choose' or d<=0:return False
    (_,_,(a,b),G)=tree
    if not 0<=a<b<6:return False
    j=P[a]^P[b]
    A=tuple(i for i in range(r) if j>>i&1)
    if set(Q for Q,_,_ in G)!=set(matchings(A)):return False
    return all(uv in Q and audit(S,n,E,r,change(P,a,b,*uv),d-1) for Q,uv,S in G)

def ordered(z,tips):
    """Actual ordered labels -> normalized boundary rows and corresponding true colors."""
    p=tuple(sum(1<<i for i,e in enumerate(tips) if z[e]>>c&1) for c in range(6))
    o=tuple(sorted(range(6),key=lambda j:(p[j],j)))
    return tuple(p[j] for j in o),o

def mask_cover(F,o,m):
    return tuple(sum(1<<o[i] for i,w in enumerate(F) if w>>j&1) for j in range(m))

def execute(tree,z,tips,leaves,walk,m):
    """Run a plan on actual exterior labels with a known physical two-color path oracle.

    walk(z,a,b) maps each end to (its partner, actual path edge list).
    Return the switched exterior, true inside labels, and open switch log.
    """
    zz=dict(z);log=[];ix={u:j for j,u in enumerate(leaves)}
    while True:
        P,oo=ordered(zz,tips)
        if tree[1]!=P:raise ValueError("incorrect exterior boundary or realized path")
        if tree[0]=='pair':return zz,mask_cover(tree[2],oo,m),tuple(log)
        _,_,(a,b),R=tree;a,b=oo[a],oo[b]
        D=walk(zz,a,b)
        Q=tuple(sorted((ix[u],ix[v]) if ix[u]<ix[v] else (ix[v],ix[u])
                       for u,(v,_) in D.items() if u<v))
        opt={q:(uv,W) for q,uv,W in R}
        (i,j),tree=opt[Q]
        v,L=D[leaves[i]];assert v==leaves[j]
        for e in L:zz[e]^=(1<<a)|(1<<b)
        log.append((a,b,i,j))

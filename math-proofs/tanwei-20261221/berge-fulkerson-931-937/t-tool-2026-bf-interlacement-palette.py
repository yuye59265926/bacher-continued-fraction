
"""A477: residual four-colour decomposition after two physical perfect matchings.
Finite simple cubic graphs.  Exact linear completion for a supplied nonzero
two-bit quotient flow; exact single-circuit cactus test without colour search.
"""
from itertools import combinations

def model(E,P,Q):
    E=tuple(sorted(E));E0=set(E);V={u for e in E for u in e}
    if len(E)!=len(E0) or any(u>=v for u,v in E):raise ValueError("simple normalized edges")
    I={u:set() for u in V}
    for u,v in E:I[u].add(v);I[v].add(u)
    if not all(len(I[u])==3 for u in V):raise ValueError("not cubic")
    for R in (P,Q):
        if not set(R)<=E0 or len(R)*2!=len(V) or {u for e in R for u in e}!=V:
            raise ValueError("actual individual perfect matchings required")
    C=set(P)^set(Q);M=set(P)&set(Q);N=E0-C-M
    def nbr(S):
        W={u:set() for u in V}
        for u,v in S:W[u].add(v);W[v].add(u)
        return W
    def walk(W,x,S):
        H=[x];prev=None
        while True:
            S.remove(x)
            J=W[x]-{prev}
            if not J:break
            y=min(J)
            if y==H[0]:break
            H.append(y);prev,x=x,y
        return tuple(H)
    W=nbr(C);S={u for u in V if W[u]};circle=[]
    while S:
        Q0=walk(W,min(S),S);assert len(Q0)%2==0;circle.append(Q0)
    W=nbr(N);S=set(V);path=[]
    while True:
        T={u for u in S if len(W[u])==1}
        if not T:break
        path.append(walk(W,min(T),S))
    rest=[]
    while S:rest.append(walk(W,min(S),S))
    return dict(E=E,C=tuple(circle),P=tuple(path),N=tuple(rest),double=frozenset(M))

def linear(rows,n):
    """XOR linear system; rows are (coefficient bit mask, bit rhs)."""
    piv={}
    for a,b in rows:
        while a:
            j=a.bit_length()-1
            if j not in piv:piv[j]=a,b;break
            x,y=piv[j];a^=x;b^=y
        if not a and b:return None
    s=0
    for j,(a,b) in sorted(piv.items()):
        if b^((a&s).bit_count()&1):s|=1<<j
    return tuple((s>>j)&1 for j in range(n))

def det(d,z):
    return ((d&1)*(z>>1))^((d>>1)*(z&1))

def complete(D,d):
    """Return four further physical edge sets, or None for this supplied direction flow."""
    C,P,N=D["C"],D["P"],D["N"]
    if len(d)!=len(P) or any(k not in (1,2,3) for k in d):raise ValueError("nonzero direction on each path")
    if any(len(V)%2 for V in N):return None
    where={};prefix={};ends={v:d[i] for i,U in enumerate(P) for v in (U[0],U[-1])}
    for j,V in enumerate(C):
        val=0
        for u in V:where[u]=j;prefix[u]=val;val^=ends[u]
        if val:return None
    rows=[]
    for i,U in enumerate(P):
        u,v=U[0],U[-1];a,b=where[u],where[v];t=d[i]
        # nonzero functional z -> det(t,z); same path quotient coset if odd length.
        f=((t>>1)<<(2*a))^((t&1)<<(2*a+1))^((t>>1)<<(2*b))^((t&1)<<(2*b+1))
        rows.append((f,((len(U)-2)&1)^det(t,prefix[u]^prefix[v])))
    g=linear(rows,2*len(C))
    if g is None:return None
    F={}
    def put(u,v,z):
        e=tuple(sorted((u,v)))
        if e in F:raise ValueError("overlap")
        F[e]=z
    for j,V in enumerate(C):
        h=g[2*j]|(g[2*j+1]<<1)
        for i,u in enumerate(V):
            h0=h^prefix[u]^ends[u]
            put(u,V[(i+1)%len(V)],1<<h0)
    for U in P:
        u=U[0];j=where[u];z=g[2*j]|(g[2*j+1]<<1);z^=prefix[u]
        m=15^((1<<z)|(1<<(z^ends[u])))
        for a,b in zip(U,U[1:]):put(a,b,m);m^=15
    for V in N:
        for i,u in enumerate(V):put(u,V[(i+1)%len(V)],3 if i%2==0 else 12)
    return tuple(tuple(e for e in D["E"] if F.get(e,0)>>i&1) for i in range(4))

def interlacement(D):
    if len(D["C"])!=1:raise ValueError("single symmetric-difference circuit required")
    I={u:j for j,u in enumerate(D["C"][0])}
    P=tuple(tuple(sorted((I[V[0]],I[V[-1]]))) for V in D["P"])
    H=tuple((i,j) for i,j in combinations(range(len(P)),2)
        if sum(P[i][0]<v<P[i][1] for v in P[j])==1)
    return H,tuple((len(V)-2)%2 for V in D["P"])

def count_parity(H,d):
    w=[0]*len(d)
    for a,b in H:
        if d[a]!=d[b]:w[a]^=1;w[b]^=1
    return tuple(w)

def binary(H,q):
    rows=[0]*len(q)
    for u,v in H:
        t=(1<<u)|(1<<v)
        rows[u]^=t;rows[v]^=t
    d=linear(zip(rows,q),len(q))
    return None if d is None else tuple(x+1 for x in d)

def blocks(n,H):
    """Tarjan edge blocks; each nontrivial cactus block is a simple circuit."""
    A=[[] for _ in range(n)]
    for j,(u,v) in enumerate(H):A[u].append((v,j));A[v].append((u,j))
    order=[-1]*n;low=[-1]*n;E=[];idx=0;groups=[]
    def dfs(u,par):
        nonlocal idx
        low[u]=order[u]=idx;idx+=1
        for v,j in A[u]:
            if j==par:continue
            if order[v]<0:
                E.append(j);dfs(v,j);low[u]=min(low[u],low[v])
                if low[v]>=order[u]:
                    Q=[]
                    while True:
                        k=E.pop();Q.append(k)
                        if k==j:break
                    groups.append(tuple(sorted(Q)))
            elif order[v]<order[u]:
                E.append(j);low[u]=min(low[u],order[v])
    for i in range(n):
        if order[i]<0:dfs(i,-1)
    return tuple(groups)

def cactus(H,q):
    """Exact for cactus H: return directions or None; ValueError if not cactus."""
    n=len(q);Bl=blocks(n,H);N=[set() for _ in q];nodes=[]
    for B in Bl:
        S={}
        for j in B:
            u,v=H[j];S.setdefault(u,[]).append((v,j));S.setdefault(v,[]).append((u,j))
        if len(B)>1 and (len(S)!=len(B) or any(len(L)!=2 for L in S.values())):
            raise ValueError("not cactus")
        nodes.append(S)
        for u in S:N[u].add(len(nodes)-1)
    A=[[] for _ in q]
    for i,(u,v) in enumerate(H):A[u].append((v,i));A[v].append((u,i))
    odd=list(q);D=set();seen=set()
    for r in range(n):
        if r in seen:continue
        seen.add(r);Q=[r];tree=[]
        for u in Q:
            for v,i in A[u]:
                if v not in seen:seen.add(v);Q.append(v);tree.append((u,v,i))
        for u,v,i in reversed(tree):
            if odd[v]:D.add(i);odd[u]^=1
        if odd[r]:return None
    for B in Bl:
        if len(B)>1 and sum(j in D for j in B)==1:D.symmetric_difference_update(B)
    col=[-1]*n;seen=set()
    for r in range(n):
        if col[r]>=0:continue
        col[r]=0;pending=[r]
        for u in pending:
            for j in sorted(N[u]-seen):
                seen.add(j);S=nodes[j];B=Bl[j]
                if len(B)==1:
                    (v,k),=S[u];col[v]=(col[u]+int(k in D))%3;pending.append(v);continue
                k=sum(i in D for i in B);assert k!=1
                t=[i%2 for i in range(k)] if k else [0]
                if k%2:t[-1]=2
                x=u;a=-1;i=0
                while True:
                    y,e=next((v,g) for v,g in S[x] if g!=a)
                    i=(i+int(e in D))%len(t)
                    if y==u:break
                    col[y]=(col[u]+t[i])%3;pending.append(y);a,x=e,y
    D0=tuple(c+1 for c in col)
    assert count_parity(H,D0)==q
    return D0

"""A480: exact local-palette union solver for a witnessed cubic five-pole.
No common matching is assumed. Sources are genuine six-cover edge profiles.
An h-edge multi-menu core is enumerated; all other decisions are 2-SAT.
"""
from collections import Counter
from itertools import combinations,product
from functools import lru_cache

def edge(u,v):return tuple(sorted((u,v)))

def geometry(E,H):
    E=tuple(sorted(E));H=tuple(H)
    if len(H)!=5 or len(set(H))!=5 or len(set(E))!=len(E) or any(u>=v for u,v in E):
        raise ValueError('normalized simple graph and five distinct hat vertices')
    if set(Counter(v for e in E for v in e).values())!={3}:raise ValueError('not cubic')
    hat={edge(H[i-1],H[i]) for i in range(5)}
    if hat!={e for e in E if set(e)<=set(H)}:raise ValueError('not an induced pentagon')
    L=tuple(e for e in E if e not in hat)
    I=tuple(tuple(i for i,e in enumerate(L) if v in e) for v in sorted({u for e in L for u in e}-set(H)))
    P=tuple(next(i for i,e in enumerate(L) if v in e) for v in H)
    J=tuple(tuple(j for Q in I if i in Q for j in Q if j!=i) for i in range(len(L)))
    return dict(E=E,H=H,L=L,I=I,P=P,J=J,hat=tuple(edge(H[i],H[(i+1)%5]) for i in range(5)))

def check(B,Z):
    if len(Z)!=len(B['L']) or any(not 0<z<64 or z.bit_count()!=2 for z in Z):
        raise ValueError('six-colour pairs, one per physical edge')
    if any(sum(Z[i] for i in U)!=63 or any(Z[i]&Z[j] for i,j in combinations(U,2)) for U in B['I']):
        raise ValueError('not a genuine pole cover')

def encode(B,F):
    F=tuple(tuple(R) for R in F)
    if len(F)!=6 or Counter(e for R in F for e in R)!=dict.fromkeys(B['L'],2):
        raise ValueError('wrong physical edge counts')
    Z=tuple(sum(1<<j for j,R in enumerate(F) if e in R) for e in B['L'])
    check(B,Z);return Z

def prep(B,S):
    S=tuple(tuple(Z) for Z in S)
    if not S:raise ValueError('one genuine source at least')
    for Z in S:check(B,Z)
    F=S[0];D=tuple(tuple(sorted(set(Z[i] for Z in S))) for i in range(len(F)))
    D=tuple((F[i],)+tuple(z for z in U if z!=F[i]) for i,U in enumerate(D))
    h=tuple(i for i,U in enumerate(D) if len(U)>2)
    pa=list(range(len(D)))
    def root(i):
        while pa[i]!=i:i=pa[i]
        return i
    for U in B['I']:
        if any(len(D[i])>2 for i in U):continue
        V=tuple(i for i in U if len(D[i])==2)
        assert len(V)!=1
        for a,b in zip(V,V[1:]):pa[root(a)]=root(b)
    groups=tuple(root(i) if len(U)==2 else -1 for i,U in enumerate(D))
    R=tuple(sorted({j for j in groups if j>=0}))
    idx={j:i for i,j in enumerate(R)}
    G=tuple(idx[j] if j>=0 else -1 for j in groups)
    return dict(B=B,S=S,D=D,core=h,groups=G,n=len(R))

def twosat(n,clauses):
    """clauses contain pairs of forbidden simultaneous variable/value literals."""
    A=[[] for _ in range(2*n)];R=[[] for _ in A]
    for a,b in clauses:
        A[a].append(b^1);R[b^1].append(a)
        A[b].append(a^1);R[a^1].append(b)
    seq=[];seen=set()
    for i in range(2*n):
        if i in seen:continue
        S=[(i,False)]
        while S:
            v,done=S.pop()
            if done:seq.append(v);continue
            if v in seen:continue
            seen.add(v);S.append((v,True))
            S.extend((u,False) for u in A[v] if u not in seen)
    co=[-1]*len(A)
    for v in reversed(seq):
        if co[v]>=0:continue
        co[v]=v;S=[v]
        for u in S:
            for w in R[u]:
                if co[w]<0:co[w]=v;S.append(w)
    if any(co[2*i]==co[2*i+1] for i in range(n)):return None
    ix={v:i for i,v in enumerate(dict.fromkeys(co[u] for u in reversed(seq)))}
    out=tuple(int(ix[co[2*i+1]]>ix[co[2*i]]) for i in range(n))
    assert all(out[a//2]!=(a&1) or out[b//2]!=(b&1) for a,b in clauses)
    return out

def solve(M,boundary=None):
    """Find an actual pole cover from input lists with the five masks specified.
    Omitting boundary asks for any cover in the box (the first source suffices).
    """
    D=M['D'];H=M['core'];G=M['groups'];B=M['B']
    if boundary is None:return M['S'][0]
    if len(boundary)!=5:raise ValueError('five exact boundary masks')
    U=list(D)
    for i,z in zip(B['P'],boundary):
        if z not in U[i]:return None
        U[i]=(z,)
    def prop(U):
        Q=[i for i,W in enumerate(U) if len(W)==1]
        for i in Q:
            z,=U[i]
            for j in B['J'][i]:
                W=tuple(w for w in U[j] if not (w&z))
                if not W:return False
                if len(W)<len(U[j]):
                    U[j]=W
                    if len(W)==1:Q.append(j)
        return True
    def leaf(U):
        cl=[]
        for i,W in enumerate(D):
            if G[i]>=0:
                for j,z in enumerate(W):
                    if z not in U[i]:cl.append((2*G[i]+j,)*2)
        for Q in B['I']:
            for i,j in combinations(Q,2):
                for a,b in product(U[i],U[j]):
                    if not a&b:continue
                    x=-1 if G[i]<0 else 2*G[i]+D[i].index(a)
                    y=-1 if G[j]<0 else 2*G[j]+D[j].index(b)
                    if x==y==-1:return None
                    if x<0:x=y
                    if y<0:y=x
                    cl.append((x,y))
        t=twosat(M['n'],cl)
        if t is None:return None
        Z=tuple(U[i][0] if j<0 else D[i][t[j]] for i,j in enumerate(G))
        check(B,Z)
        assert tuple(Z[i] for i in B['P'])==tuple(boundary)
        return Z
    def run(U):
        if not prop(U):return None
        j=min((i for i in H if len(U[i])>1),key=lambda i:len(U[i]),default=-1)
        if j<0:return leaf(U)
        for z in U[j]:
            W=U.copy();W[j]=(z,)
            Y=run(W)
            if Y is not None:return Y
        return None
    return run(U)

@lru_cache(None)
def cap(Q):
    """Exact real pentagon boundary extension. Output masks in cyclic edge order."""
    assert len(Q)==5
    R=[0]*5
    for j in range(6):
        A={i for i,v in enumerate(Q) if not v>>j&1}
        if not A:continue
        W=[]
        for i in A:
            if len(A)==2 and (i+1)%5 in A:W.append((i,))
            if len(A)==4 and {(i+1)%5,(i+2)%5,(i+3)%5}<=A:W.append((i,(i+2)%5))
        if len(W)!=1:return None
        for i in W[0]:R[i]|=1<<j
    return tuple(R) if all(v.bit_count()==2 for v in R) else None

def matchings(B,Z,R):
    check(B,Z)
    assert R==cap(tuple(Z[i] for i in B['P']))
    D=dict(zip(B['L'],Z));D.update(dict(zip(B['hat'],R)))
    return tuple(tuple(e for e in B['E'] if D[e]>>i&1) for i in range(6))

def transfer(B,A,Z):
    """Exact physical components for mixing two complete six-colour profiles."""
    pa=list(range(len(A)))
    def root(i):
        while pa[i]!=i:i=pa[i]
        return i
    for Q in B['I']:
        U=[None]*6;V=[None]*6
        for i in Q:
            for c in range(6):
                if A[i]>>c&1:U[c]=i
                if Z[i]>>c&1:V[c]=i
        for i,j in zip(U,V):pa[root(i)]=root(j)
    return tuple(root(i) for i in range(len(A)))

def type5(P):
    S=tuple(tuple(i+1 for i,z in enumerate(P) if not z>>c&1) for c in range(6))
    if () in S:return ('star',)
    return tuple(sorted(Q for Q in S if len(Q)==2))

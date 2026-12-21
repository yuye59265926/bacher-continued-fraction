"""A467: physical twin-pair splitting, signed cubic quotient, and local unmixing.
Standard library only. Input is a BF-labelled cubic (multi)pole with distinct
leaf stubs and paired boundary; no BF-colourability search or menu claim.
"""
from itertools import combinations

def setup(n,E,Z):
    if len(E)!=len(Z):raise ValueError("edge/label mismatch")
    I=[[] for _ in range(n)]
    for j,(a,b) in enumerate(E):
        if not 0<=min(a,b)<n or a==b:raise ValueError("invalid pole edge")
        for v in (a,b):
            if v<n:I[v].append(j)
    if any(len(R)!=3 for R in I):raise ValueError("not cubic at inner vertices")
    if len({max(e) for e in E if max(e)>=n})!=sum(max(e)>=n for e in E):
        raise ValueError("stubs must have distinct leaf ends")
    if any(not 0<g<64 or g.bit_count()!=2 for g in Z):raise ValueError("invalid label")
    if any(Z[a]|Z[b]|Z[c]!=63 for a,b,c in I):raise ValueError("not a BF colouring")
    return I

def choose_sign(V,A):
    """A consists of (u,v,missing type, ordered physical path), ids by position."""
    I={v:[] for v in V}
    for j,(u,v,_,P) in enumerate(A):
        q=(len(P)-1)%2;I[u].append((v,j,q));I[v].append((u,j,q))
    z={};path={}
    for v in sorted(V):
        if v in z:continue
        z[v]=0;path[v]=set();W=[v]
        for u in W:
            for w,j,q in I[u]:
                if w not in z:
                    z[w]=z[u]^q;path[w]=path[u]^{j};W.append(w)
                elif z[w]!=(z[u]^q):
                    J=tuple(sorted(path[w]^path[u]^{j}))
                    assert sum((len(A[r][3])-1) for r in J)%2
                    return None,J
    return z,()

def audit(n,E,Z,pairs=(3,12,48)):
    if (len(pairs)!=3 or any(not 0<z<64 or z.bit_count()!=2 for z in pairs)
            or (pairs[0]|pairs[1]|pairs[2])!=63):
        raise ValueError("bad twin blocks")
    I=setup(n,E,Z);pair={z:i for i,z in enumerate(pairs)}
    if any(z not in pair for e,z in zip(E,Z) if max(e)>=n):
        raise ValueError("a split boundary does not have the claimed loop model")
    split={j:next(k for k,c in enumerate(pairs) if not c&z)
           for j,z in enumerate(Z) if z not in pair}
    F=[tuple(j for j in Q if j in split) for Q in I]
    for v,Q in enumerate(F):
        if len(Q)==2:
            k,={split[j] for j in Q};a,=set(I[v])-set(Q);assert Z[a]==pairs[k]
        elif len(Q)==3:assert {split[j] for j in Q}=={0,1,2}
        else:assert len(Q)==0
    S=set(split);out=[]
    while S:
        j=min(S);V=set();U=[j];S.remove(j)
        for j in U:
            for v in E[j]:
                V.add(v)
                for h in F[v]:
                    if h in S:S.remove(h);U.append(h)
        B=tuple(v for v in sorted(V) if len(F[v])==3)
        J=set(U);A=[];cycle=[]
        if B:
            for u in B:
                for j in F[u]:
                    if j not in J:continue
                    cur=u;Q=[]
                    while True:
                        J.remove(j);Q.append(j);a,b=E[j];cur=a+b-cur
                        if len(F[cur])==3:break
                        j,=set(F[cur])-{j}
                    assert u!=cur and len({split[t] for t in Q})==1
                    A.append((u,cur,split[Q[0]],tuple(Q)))
            assert not J
        else:
            j=min(J);u=E[j][0]
            while J:
                J.remove(j);cycle.append(j);a,b=E[j];u=a+b-u
                Q=set(F[u])&J
                if J:j,=Q
            assert len(cycle)%2==0
        z,bad=choose_sign(B,A)
        d=tuple(j for j,(a,b) in enumerate(E) if (a in V)^(b in V))
        out.append(dict(vertices=tuple(sorted(V)),branch=B,arcs=tuple(A),cycle=tuple(cycle),
                        signs=z,odd=bad,cut=d,n2=len(V)-len(B)))
    return dict(pairs=tuple(pairs),components=tuple(out),split=split)

def unmix(n,E,Z,A):
    """Erase every soluble component with fixed exterior and lists; locks remain."""
    Y=list(Z);p=A["pairs"]
    def put(path,k,x):
        for j in path:
            Y[j]=p[x];x=3-k-x
    for C in A["components"]:
        z=C["signs"]
        if z is None:continue
        for u,_,k,Q in C["arcs"]:put(Q,k,(k+1+z[u])%3)
        if C["cycle"]:
            Q=C["cycle"];k=A["split"][Q[0]];put(Q,k,(k+1)%3)
    setup(n,E,Y)
    return tuple(Y)

def k4_body(lengths):
    """Simple K4 split body with equal opposite lengths, and pure leaf stubs."""
    if len(lengths)!=3 or min(lengths)<1:raise ValueError("need three positive lengths")
    F=(((0,1),(2,3)),((0,2),(1,3)),((0,3),(1,2)))
    G=[];tag=[];attach=[];n=4
    for k in range(3):
        for u,v in F[k]:
            w=u
            for _ in range(lengths[k]-1):
                G.append((w,n));tag.append(k);attach.append((n,k));w=n;n+=1
            G.append((w,v));tag.append(k)
    Z=[0]*len(G)
    for k in range(3):
        H={j for j,i in enumerate(tag) if i!=k}
        while H:
            j=min(H);u=G[j][0];t=0
            while j in H:
                H.remove(j);Z[j]|=1<<(2*k+t);t^=1
                a,b=G[j];u=a+b-u
                H0=tuple(e for e in H if u in G[e])
                if not H0:assert t==0;break
                j,=H0
    for t,(v,k) in enumerate(attach):
        G.append((v,n+t));Z.append(3<<(2*k))
    setup(n,G,Z)
    return n,tuple(G),tuple(Z)

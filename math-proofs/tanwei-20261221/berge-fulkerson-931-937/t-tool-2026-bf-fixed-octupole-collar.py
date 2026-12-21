
"""A470: exact local frozen-collar test for a specified genuine W8 and a loop [14]/[24].
Input is a labeled physical BF cover of the left five-pole, with boundary leaves
cap=(c1,c2,c3,c4,c5) in cycle order and W8 normalized at vertices 0..11.
No graph packages. A witness is a physically checked six-cover, not a route-only state.
This makes no claim about changing the exterior six-cover and then trying again.
"""
from collections import defaultdict
from itertools import combinations,product
W=((0,4),(1,4),(2,5),(3,5),(0,6),(2,6),(1,7),(3,7),(0,8),(3,8),
   (1,9),(9,10),(10,11),(2,11))
B=(20,40,36,24,33,18,17,34,10,5,6,9,6,9)
HAT=(12,13,14,15,16)
P=(4,5,6,7,8,9,10,11)
T=(0,0,1,1,2,2,2,2)
GB=(3,12,48)

def cover(n,M,cap):
    if len(cap)!=5 or len(set(cap))!=5 or not set(cap)<=set(range(n)):raise ValueError("five leaves required")
    I=[[] for _ in range(n)]
    for (u,v),z in M.items():
        if not 0<=u<v<n or not 0<=z<64 or z.bit_count()!=2:raise ValueError("edge or label")
        I[u].append(z);I[v].append(z)
    for u,A in enumerate(I):
        if u in cap:
            if len(A)!=1:raise ValueError("cap leaf")
        elif len(A)!=3 or sum(A)!=63 or A[0]&A[1] or A[0]&A[2] or A[1]&A[2]:
            raise ValueError("not a physical BF cover")
    return tuple(I[u][0] for u in cap)

def title(c):
    """Each true matching has one, three, or five of the fixed five leaves."""
    rows=tuple(tuple(j+1 for j,z in enumerate(c) if z>>k&1) for k in range(6))
    if any(len(r)==5 for r in rows):return ('star',)
    tr=tuple(sorted(tuple(j for j in range(1,6) if j not in r) for r in rows if len(r)==3))
    if len(tr)!=2:raise ValueError("not a five-pole profile")
    return tr

def matchings(Q):
    if not Q:yield ();return
    u,*Q=Q
    for v in Q:
        for R in matchings(tuple(x for x in Q if x!=v)):
            yield ((u,v),)+R

def pairwalk(M,a,b):
    """Physical components for exactly one of a,b on an edge."""
    ib=(1<<a)|(1<<b); N=defaultdict(list)
    for e,z in sorted(M.items()):
        if (z&ib).bit_count()==1:
            u,v=e;N[u].append((v,e));N[v].append((u,e))
    if any(len(S)>2 for S in N.values()):raise ValueError("not a two-palette path graph")
    D={}
    for u in sorted(N):
        if len(N[u])!=1 or u in D:continue
        j=u;e0=None;path=[]
        while True:
            L=[(v,e) for v,e in N[j] if e!=e0]
            if not L:break
            (j,e0),=L
            path.append(e0)
        if j==u:raise ValueError("invalid route endpoint")
        D[u]=(j,tuple(path));D[j]=(u,tuple(reversed(path)))
    return D

def real_pairs(D,names):
    if not set(D)<=names.keys():raise ValueError("unexpected route endpoint")
    return tuple(sorted(tuple(sorted((names[u],names[v]))) for u,(v,q) in D.items() if u<v))

def paste(I,O):
    """Paste the two actual route restrictions; discard closed components."""
    D=defaultdict(set)
    for u,v in tuple(I)+tuple(O):
        D[u].add(v);D[v].add(u)
    S=set(D);out=[]
    while S:
        u=min(S);S.remove(u);Q=[u]
        for v in Q:
            for w in sorted(D[v]&S):S.remove(w);Q.append(w)
        r=tuple(sorted(v for v in Q if v>=8))
        if r:
            if len(r)!=2:raise ValueError("not a splice between two valid route matchings")
            out.append(r)
    return tuple(sorted(out))

def phase(gb=GB):
    """All exact internal W labels at this fixed labeled boundary."""
    if len(gb)!=3 or any(p.bit_count()!=2 for p in gb) or sum(gb)!=63 or any(a&b for a,b in combinations(gb,2)):
        raise ValueError("three disjoint whole pairs required")
    M=tuple(1<<i for x in gb for i in range(6) if x>>i&1)
    for h in range(8):
        yield dict(zip(W,(sum(M[i^(1 if h>>(i//2)&1 else 0)] for i in range(6) if z>>i&1) for z in B)))

def matrices(gb=GB):
    """Pairs of whole-group indices to all local route matchings, 0..7 W-tip order."""
    S={}
    for a,b in combinations(range(3),2):
        x=next(k for k in range(6) if gb[a]>>k&1);y=next(k for k in range(6) if gb[b]>>k&1)
        t=set()
        for M in phase(gb):
            M.update({(v,12+i):gb[T[i]] for i,v in enumerate(P)})
            t.add(real_pairs(pairwalk(M,x,y),{12+i:i for i in range(8)}))
        S[a,b]=tuple(sorted(t))
    return S

def collar(n,M,cap=HAT):
    """Return the frozen exterior response and a full two-switch cap certificate if found."""
    Y=cover(n,M,cap)
    X=title(Y)
    if X not in (((1,4),(1,4)),((2,4),(2,4))):raise ValueError("need actual MMT [14] or [24]")
    if set(cap)&set(range(12)) or set(e for e in M if e[1]<12)!=set(W):
        raise ValueError("need the literal disjoint W8")
    E=[e for e in M if e[0]<12<=e[1]]
    if sorted(e[0] for e in E)!=list(P):raise ValueError("one genuine W exit at each tip required")
    w={v:z for e,z in M.items() for v in e if v in P and e in E}
    gb=(w[4],w[6],w[8])
    if tuple(w[k] for k in P)!=tuple(gb[k] for k in T) or set(Y)!=set(gb):
        raise ValueError("need same actual twin groups")
    x=X[0][0]-1;y=1-x
    cid={v:8+i for i,v in enumerate(cap)}
    names={**{n+i:i for i in range(8)},**cid}
    Q={tuple(sorted((n+(u-4) if u<12 else u,v))):z for (u,v),z in M.items() if v>=12}
    args=(tuple(k for k in range(6) if Y[x]>>k&1),tuple(k for k in range(6) if Y[y]>>k&1))
    key=tuple(sorted((gb.index(Y[x]),gb.index(Y[y]))))
    PTT=matrices(gb)[key];rs={};route12=None;twice=None
    for a,b in product(*args):
        O=real_pairs(pairwalk(Q,a,b),names)
        R=tuple(sorted({paste(I,O) for I in PTT}))
        rs[a,b]=(O,R)
        if route12 is not None or not any((8,9) in r for r in R):continue
        for h,J in enumerate(phase(gb)):
            F={**M,**J}
            z=pairwalk(F,a,b).get(cap[x])
            if z is not None and z[0]==cap[y]:
                for e in z[1]:F[e]^=(1<<a)|(1<<b)
                assert title(cover(n,F,cap))==((1,4),(2,4))
                route12=dict(labels=F,palette=(a,b),phase=h,path=z[1])
                break
        assert route12 is not None
    for h,J in enumerate(phase(gb)):
        if twice is not None:break
        F={**M,**J}
        for k in (0,1):
            p0=(args[0][0],args[1][k]);p1=(args[0][1],args[1][1-k])
            d0=pairwalk(F,*p0)[cap[x]];d1=pairwalk(F,*p1)[cap[x]]
            if d0[0] not in (cap[2],cap[4]) or d1[0] not in (cap[2],cap[4]):continue
            Q0=dict(F)
            # The two disjoint color-pair indicators commute even on a shared edge.
            for pp,dd in ((p0,d0),(p1,d1)):
                for e in dd[1]:Q0[e]^=(1<<pp[0])|(1<<pp[1])
            targets=tuple(cap.index(d[0])+1 for d in (d0,d1))
            tau=tuple(sorted(tuple(sorted((4,t))) for t in targets))
            assert title(cover(n,Q0,cap))==tau
            Full=cap_fill(n,Q0,cap)
            assert Full
            twice=dict(labels=Q0, capped=Full, phase=h, palettes=(p0,p1), paths=(d0[1],d1[1]),targets=targets)
            break
    direct=tuple((cid[v]-7,u-4) for u,v in sorted(E) if v in cid)
    return dict(admits_12=route12 is not None, ordinary_12=route12, double=twice, restrictions=rs, direct=tuple(sorted(direct)), groups=key)

def cap_fill(n,M,cap=HAT):
    """Optional exact small closure: fill the missing real pentagon or return None."""
    Y=cover(n,M,cap);G=tuple(tuple(sorted((cap[j],cap[(j+1)%5]))) for j in range(5))
    L=[]
    for c in range(6):
        want={v for v,z in zip(cap,Y) if not z>>c&1};opts=[]
        for p in range(32):
            A=[v for k,e in enumerate(G) if p>>k&1 for v in e]
            if len(set(A))==len(A) and set(A)==want:opts.append(p)
        L.append(opts)
    for q in product(*L):
        r={e:sum(1<<i for i,p in enumerate(q) if p>>j&1) for j,e in enumerate(G)}
        if all(x.bit_count()==2 for x in r.values()):
            return {**M,**r}

"""A455: exact restricted-palette BF restoration from a proper 3-edge-colouring.

Edges are pairs of nonnegative endpoints; interior v<n and exterior (leaf)
endpoint v>=n. Interior vertices must each have incident colours 0,1,2.
An output mask packs two of six row labels (bits 0..5).
Coloured edges of original colour 1 or 2 can take only their own two labels
plus the two label-0 labels. Colour 0 may take any pair. By default any
0-i component not touching a port has inactive i-edges (original pair).
If allow_cycles=True these components are selectable too.
Not found means infeasible only in that precise restricted class.
"""
from collections import defaultdict
from itertools import product

M = 3
ORIG = (3, 12, 48)

def components(E, selected):
    adj = defaultdict(list)
    for i in selected:
        for v in E[i]:
            adj[v].append(i)
    rem = set(selected); out = []
    for i in selected:
        if i not in rem: continue
        todo = [i]; rem.remove(i)
        for j in todo:
            for v in E[j]:
                for k in adj[v]:
                    if k in rem:
                        rem.remove(k); todo.append(k)
        out.append(tuple(sorted(todo)))
    return out

def data(n, E, c):
    assert len(E) == len(c)
    inc = [[None]*3 for _ in range(n)]
    port = {}
    for i, ((u,v), k) in enumerate(zip(E,c)):
        assert u != v and 0 <= k <= 2
        assert 0 <= u and 0 <= v and min(u,v) < n
        for x in (u,v):
            if x < n:
                assert inc[x][k] is None
                inc[x][k] = i
            else:
                assert x not in port
                port[x] = i
    assert all(None not in q for q in inc)
    return inc, port

def port_pairing(n, E, c, kind):
    """Return (leaf,leaf,edge-index tuple) on each open 0-kind component."""
    _, port = data(n, E, c)
    inv = {i:v for v,i in port.items()}
    answer = []
    for cc in components(E, [i for i,k in enumerate(c) if k in (0,kind)]):
        p = sorted(inv[i] for i in cc if i in inv)
        if p:
            assert len(p) == 2
            answer.append((p[0],p[1],cc))
    return tuple(answer)

def assignments(n, E, c, *, allow_cycles=False):
    """Yield (port mask tuple in leaf order, full edge mask tuple, activity).
    For many disconnected XOR components the interior-only free bit is
    canonically 0, preserving *all* achievable port vectors. Witnesses are
    actual edge assignments; no SAT package or graph library needed.
    """
    inc, ports = data(n,E,c)
    pidx = tuple(i for v,i in sorted(ports.items()))
    ps = set(pidx)
    index = [{}, {}, {}]
    kind = []
    flexible = []
    for k in (1,2):
        for cc in components(E, [i for i,t in enumerate(c) if t in (0,k)]):
            q = len(kind); kind.append(k)
            if allow_cycles or any(i in ps for i in cc):
                flexible.append(q)
            index[k].update((i,q) for i in cc)
    zero = [i for i,t in enumerate(c) if t == 0]
    a = [0]*len(kind)
    for act in product(range(3), repeat=len(flexible)):
        for q,t in zip(flexible,act):
            a[q] = t
        if any(a[index[1][i]]+a[index[2][i]]>2 for i in zero):
            continue
        X = [i for i,k in enumerate(c) if k and a[index[k][i]] == 1]
        adj = {i:[] for i in X}
        def eq(i,j,d):
            adj[i].append((j,d)); adj[j].append((i,d))
        for _,j,k in inc:
            if j in adj and k in adj:
                eq(j,k,1)
        for i in zero:
            v,w = E[i]
            if max(v,w) < n:
                for k in (1,2):
                    j,h = inc[v][k],inc[w][k]
                    if j in adj and inc[v][3-k] not in adj:
                        eq(j,h,0)
        rep = {}
        count = 0; ok = True
        for i in X:
            if i in rep: continue
            obs = [i]; rep[i] = (count,0)
            for j in obs:
                for k,d in adj[j]:
                    r = rep[j][1]^d
                    if k not in rep:
                        rep[k] = (count,r); obs.append(k)
                    elif rep[k] != (count,r):
                        ok = False
            count += 1
        if not ok:
            continue
        at_boundary = set()
        for i in pidx:
            j = E[i][0] if E[i][0]<n else E[i][1]
            check = (i,) if c[i] else inc[j][1:]
            at_boundary.update(rep[h][0] for h in check if h in rep)
        at_boundary = sorted(at_boundary)
        menus = []
        for q,k in enumerate(kind):
            p = ORIG[k]
            menus.append((p,) if a[q]==0 else ((p&-p,p^(p&-p)) if a[q]==1 else (0,)))
        for retain in product(*menus):
            for z in product((0,1),repeat=len(at_boundary)):
                x = dict(zip(at_boundary,z)); d = [0]*len(E)
                for i,k in enumerate(c):
                    if k:
                        q = index[k][i]; t = a[q]
                        m = 0 if t==0 else (M if t==2 else 1<<(x.get(rep[i][0],0)^rep[i][1]))
                        d[i] = retain[q]|m
                for i in zero:
                    v,w = E[i]
                    if v>=n: v,w=w,v
                    j,k = inc[v][1:]
                    d[i] = 63^(d[j]|d[k])
                    assert d[j]&d[k] == 0 and d[i].bit_count()==2
                    if w<n:
                        j,k = inc[w][1:]
                        assert d[i] == 63^(d[j]|d[k])
                yield tuple(d[i] for i in pidx), tuple(d), tuple(a)

def pentagon_compatible(ports, order=(0,2,4,1,3)):
    """ports are five pair masks in ascending external-leaf order.
    order is the cap cyclic order of these positions (default diagonals 0..4).
    """
    if len(ports)!=5 or any(m<1 or m>=64 or m.bit_count()!=2 for m in ports):
        return False
    assert sorted(order)==list(range(5))
    supports = [{j for j,m in enumerate(ports) if (m>>i)&1} for i in range(6)]
    if any(len(s) not in (1,3,5) for s in supports):
        return False
    bad = [{0,1,2,3,4}-s for s in supports if len(s)==3]
    adj = {frozenset((order[i-1],order[i])) for i in range(5)}
    return len(bad)==0 or (len(bad)==2 and all(frozenset(s) in adj for s in bad))

def witness(n,E,c,*,order=(0,2,4,1,3),allow_cycles=False):
    for ports, full, activity in assignments(n,E,c,allow_cycles=allow_cycles):
        if pentagon_compatible(ports,order):
            return ports,full,activity
    return None


def endpoint_partners(E, paths, ports):
    adj=defaultdict(list)
    for i in paths:
        u,v=E[i]
        adj[u].append((v,i)); adj[v].append((u,i))
    answer={}
    parts={}
    for s in ports:
        if s in answer: continue
        u=s; last=-1; undone=[]
        while True:
            nxt=[(v,i) for v,i in adj[u] if i!=last]
            if not nxt: break
            assert len(nxt)==1
            u,last=nxt[0]; undone.append(last)
        assert u!=s and u in ports
        answer[s]=u; answer[u]=s
        parts[s]=tuple(undone); parts[u]=tuple(reversed(undone))
    return answer,parts

def bridge_blocks(adj):
    """IDs of non-bridge blocks of a multigraph, explicit edge identifiers."""
    N=len(adj); stamp=[-1]*N; low=[0]*N; serial=0; bridges=set()
    for r in range(N):
        if stamp[r]>=0: continue
        stamp[r]=low[r]=serial; serial+=1
        stack=[(r,-1,-1,iter(adj[r]))]
        while stack:
            u,p,h,it=stack[-1]
            z=next(it,None)
            if z is None:
                stack.pop()
                if h!=-1:
                    if low[u]>stamp[p]: bridges.add(h)
                    low[p]=min(low[p],low[u])
                continue
            v,e=z
            if e==h: continue
            if stamp[v]>=0:
                low[u]=min(low[u],stamp[v])
            else:
                stamp[v]=low[v]=serial; serial+=1
                stack.append((v,u,e,iter(adj[v])))
    ids=[-1]*N
    for u in range(N):
        if ids[u]>=0: continue
        ids[u]=u; todo=[u]
        for p in todo:
            for q,e in adj[p]:
                if e not in bridges and ids[q]<0:
                    ids[q]=u; todo.append(q)
    return ids

def two_track_restore(n,E,c,*,allow_cycles=True,prune=True):
    """Exact for the major-centred palette under XII's fixed-seed setup.
    In increasing leaf order original port colours must be (1,2,0,0,0),
    the two moving Kempe paths must be 0->2 (0-1) and 1->4 (0-2),
    and must intersect. Cap cyclic order is (0,2,4,1,3).
    Output {'witness': ..., 'base_pairing': ..., 'closed': ...,
            'kept': ..., 'tested': ...}. The found full masks are for L.
    Failure is for this seed/palette, NOT for all BF covers.
    """
    inc,p=data(n,E,c)
    leaves=sorted(p)
    if len(leaves)!=5 or tuple(c[p[i]] for i in leaves)!=(1,2,0,0,0):
        raise ValueError("expected port colours (1,2,0,0,0)")
    X,Y=leaves[:2]; U,V=leaves[2], leaves[4]
    first=next((j,set(ids)) for i,j,ids in port_pairing(n,E,c,1) if i==X)
    second=next((j,set(ids)) for i,j,ids in port_pairing(n,E,c,2) if i==Y)
    if first[0]!=U or second[0]!=V or not(first[1]&second[1]):
        raise ValueError("expected forced intersecting paths 0->2 and 1->4")
    A,B=first[1],second[1]; ids=[(1,A),(2,B)]
    pidx=set(p.values())
    for k in (1,2):
        for C in components(E,[i for i,v in enumerate(c) if v in (0,k)]):
            if not pidx.intersection(C): ids.append((k,set(C)))
    kept=list(range(2,len(ids))) if allow_cycles else []
    if prune and kept:
        owners = [{},{},{}]
        for j,(k,C) in enumerate(ids):
            for i in C:
                if c[i]==0: owners[k][i]=j
        adj=[[] for _ in ids]
        for i,j in owners[1].items():
            if i in owners[2]:
                h=owners[2][i];adj[j].append((h,i));adj[h].append((j,i))
        b=bridge_blocks(adj)
        kept=[i for i in kept if b[i] in (b[0],b[1])]
    pts=(X,Y,U,V)
    base,_=endpoint_partners(E,A^B,pts)
    result={"witness":None,"base_pairing":tuple(leaves.index(base[i]) for i in pts),
            "closed":len(ids)-2,"kept":len(kept),"tested":0}
    for bits in product((0,1),repeat=len(kept)):
        S=A.copy();T=B.copy()
        for j,x in zip(kept,bits):
            if x:
                k,C=ids[j]
                (S if k==1 else T).update(C)
        result["tested"]+=1
        end,seg=endpoint_partners(E,S^T,pts)
        if end[X]==U: continue
        # Two 3-colourings, then exchange their original-major rows
        # on the actual resulting path at X. Its endpoint decides
        # star (end X = V) or two cap edges (end X = Y), checked below.
        take=set(seg[X])
        ff=[]
        for i,k in enumerate(c):
            u=(1-k if i in S else k)
            v=(2-k if i in T else k)
            q=(1<<u)|(1<<(3+v))
            if i in take: q^=9
            ff.append(q)
        port_masks=tuple(ff[p[i]] for i in leaves)
        assert pentagon_compatible(port_masks)
        assert all(sum(ff[i].bit_count() for i in L)==6 and
                   (ff[L[0]]|ff[L[1]]|ff[L[2]])==63 for L in inc)
        result["witness"]=(port_masks,tuple(ff),tuple(j-2 for j,x in zip(kept,bits) if x))
        return result
    return result

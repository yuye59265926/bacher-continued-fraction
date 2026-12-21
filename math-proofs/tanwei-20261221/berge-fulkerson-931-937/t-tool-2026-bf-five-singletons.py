"""A456: cross-seed singleton certificates for a cubic five-pole and pentagon cap.

Edges have interior vertices 0..n-1, with five dangling edges last, terminal
vertices exactly n,n+1,...,n+4 in *diagonal* order. The cap edges are i--i+2.
Colours of an input seed at terminals i,i+1 are 1,2; remaining terminals 0.
The exact five-round enumeration assumes the capped graph is not ordinarily
three-edge-colourable. If a supposedly forced path does not match, the run
raises an error rather than certifying anything. No external dependencies.
"""
from collections import Counter, defaultdict
from itertools import combinations

def incidence(n,E):
    I=[[] for _ in range(n+5)]
    for j,(u,v) in enumerate(E):
        assert u!=v and 0<=min(u,v)<n and max(u,v)<n+5
        I[u].append(j);I[v].append(j)
    assert all(len(x)==3 for x in I[:n])
    assert all(I[n+i]==[len(E)-5+i] for i in range(5))
    return I

def check_seed(n,E,c,i,I=None):
    I=I if I is not None else incidence(n,E)
    if len(c)!=len(E) or any({c[j] for j in q}!={0,1,2} for q in I[:n]):
        raise ValueError("invalid proper three-edge-colouring")
    if c[-5+i] != 1 or c[len(E)-5+(i+1)%5] != 2 or c[-5:].count(0)!=3:
        raise ValueError("unexpected seed boundary")

def _open(n,E,c,i,I):
    u=n+i;e=I[u][0];ans=[]
    while True:
        ans.append(e)
        a,b=E[e];v=b if u==a else a
        if v>=n:break
        u=v
        e=next(j for j in I[u] if j!=e and c[j]!=2)
    if v!=n+(i+2)%5:
        raise ValueError("forced endpoint failed; check non-3-colourable cap")
    return ans

def step(n,E,c,i,I=None):
    I=I if I is not None else incidence(n,E)
    p=_open(n,E,c,i,I)
    rename=(0,2,1)
    d=[rename[k] for k in c]
    for j in p:d[j]=rename[1-c[j]]
    return tuple(d)

def row(c,k):
    return sum(1<<i for i,x in enumerate(c) if x==k)

def canonical_prefix(n,E,c,i,I=None):
    """Return four singleton rows in physical cyclic order from i, plus state i+2."""
    I=I if I is not None else incidence(n,E)
    d=step(n,E,c,i,I)
    z=step(n,E,d,(i+1)%5,I)
    rows=(row(c,1),row(d,1),row(z,1),row(z,2))
    return rows,z

def _from_rotation(rows,i):
    return tuple(rows[-i:]+rows[:-i] if i else rows)

def _closed_components(n,E,c,I):
    rem={j for j,k in enumerate(c) if k!=2}
    for e in range(len(E)):
        if e not in rem:continue
        todo=[e];rem.remove(e)
        for j in todo:
            for v in E[j]:
                for k in I[v]:
                    if k in rem:rem.remove(k);todo.append(k)
        yield tuple(sorted(todo)), any(max(E[j])>=n for j in todo)

def close_tail(n,E,c,i,*,allow_cycles=True,I=None):
    """Fixed seed and first two ordinary switches; fill last singleton.
    Return exact obstruction if no choices: an on-path forbidden edge, or a
    closed cycle with one forbidden edge in each parity. With cycles frozen,
    a forbidden edge on its unmodified ordinary parity is also an obstruction.
    """
    I=I if I is not None else incidence(n,E)
    rows,d=canonical_prefix(n,E,c,i,I)
    F=rows[0]&rows[2]
    p=set(_open(n,E,d,(i+2)%5,I))
    forced=row(d,1)
    for j in p:forced^=1<<j
    if not allow_cycles:
        if F&forced:
            b=F&forced
            return {'rows':None,'obstruction':('ordinary', (b&-b).bit_length()-1)}
        return {'rows':_from_rotation(rows+(forced,),i),'closed_switches':()}
    switches=[]; last=0
    for J,on_boundary in _closed_components(n,E,d,I):
        O=J[0] in p
        u=sum(1<<j for j in J if d[j]==1)
        v=sum(1<<j for j in J if d[j]==0)
        if on_boundary:
            x=v if O else u
            if F&x:
                z=F&x
                return {'rows':None,'obstruction':('forced_path',(z&-z).bit_length()-1,J)}
        elif not F&u:x=u
        elif not F&v:x=v;switches.append(J)
        else:
            a=F&u;b=F&v
            return {'rows':None,'obstruction':('cycle_both_parities',
                      (a&-a).bit_length()-1,(b&-b).bit_length()-1,J)}
        last|=x
    assert not last&F
    return {'rows':_from_rotation(rows+(last,),i),'closed_switches':tuple(switches)}

def star_labels(n,E,rows,I=None):
    """Check five singleton masks (physical port i in row i), add sixth star."""
    I=I if I is not None else incidence(n,E)
    if len(rows)!=5:return None
    for k,r in enumerate(rows):
        if r<0 or r.bit_length()>len(E):return None
        if (r>>(len(E)-5)) != 1<<k:return None
        if any(sum(r>>i&1 for i in P)!=1 for P in I[:n]):return None
    ff=[]
    for j in range(len(E)):
        q=sum(1<<i for i,r in enumerate(rows) if r>>j&1)
        if q.bit_count()>2:return None
        ff.append(q|(32 if q.bit_count()==1 else 0))
    if any(q.bit_count()!=2 for q in ff):return None
    assert all((ff[u]|ff[v]|ff[w])==63 for u,v,w in I[:n])
    return tuple(ff)

def seed_layers(n,E,C0,I=None):
    """All five fibres if C0 is exhaustive. Each layer is a tuple of seeds."""
    I=I if I is not None else incidence(n,E)
    layers=[tuple(C0)]
    for i in range(4):
        layers.append(tuple(step(n,E,c,i,I) for c in layers[-1]))
    return tuple(layers)

def monodromy(n,E,L,I=None):
    I=I if I is not None else incidence(n,E)
    # seed_layers uses the deterministic first four shifts; in explicit input
    # don't assume that layers are ordered in the corresponding way.
    P={}
    for c in L[0]:
        d=c
        for i in range(5):d=step(n,E,d,i,I)
        P[c]=d
    assert set(P)==set(P.values())
    rem=set(P);hist=Counter()
    while rem:
        s=min(rem);k=0;d=s
        while d in rem:
            k+=1;rem.remove(d);d=P[d]
        assert d==s
        hist[k]+=1
    return hist

def adjacent_layers(L):
    nxt=[]
    for col in L:
        r=defaultdict(set)
        for c in col:r[row(c,1)].add(row(c,2))
        nxt.append(r)
    return nxt

def matching_cycle(L):
    """Directed five-step returning walk, allowing ordinary closed switches."""
    nxt=adjacent_layers(L)
    for a in sorted(nxt[0]):
        R={a:(a,)}
        for i in range(5):
            S={}
            for u,path in R.items():
                for v in sorted(nxt[i].get(u,())):
                    if v not in S:S[v]=path+(v,)
            R=S
        if a in R:return R[a][:-1]
    return None

def pack(L):
    """Exact for the supplied ordinary singleton sets, not all possible rows."""
    lists=[tuple(sorted({row(c,1) for c in S})) for S in L]
    order=tuple(sorted(range(5),key=lambda i:len(lists[i])))
    def rec(U,T,k):
        if k==5:return ()
        i=order[k]
        for x in lists[i]:
            if x&T:continue
            r=rec(U|x,T|(U&x),k+1)
            if r is not None:return ((i,x),)+r
        return None
    a=rec(0,0,0)
    return tuple(x for i,x in sorted(a)) if a is not None else None

def solve(n,E,L,*,allow_pack=False,I=None):
    """Prefer no closed swaps, then last-step closed switches, then packing."""
    I=I if I is not None else incidence(n,E)
    for optional in (False,True):
        for i,S in enumerate(L):
            for c in S:
                r=close_tail(n,E,c,i,allow_cycles=optional,I=I)
                if r['rows'] is not None:
                    labels=star_labels(n,E,r['rows'],I)
                    assert labels is not None
                    return {'method':'tail' if optional else 'open','i':i,
                            'seed':c,'labels':labels,**r}
    if allow_pack:
        r=pack(L)
        if r is not None:
            labels=star_labels(n,E,r,I); assert labels is not None
            return {'method':'pack','labels':labels,'rows':r}
    return None

"""A482: physical minority-A carrier for the named #958 two-leaf alignment.
A481/A480 same-directory dependencies. Linear construction or exact
named-boundary dichotomy for matching-type boxes with one rotation.
"""
from collections import defaultdict,deque
from functools import reduce
from operator import xor
from pathlib import Path
from runpy import run_path
T=run_path(str(Path(__file__).with_name('t-tool-2026-bf-matching-ternary-centres.py')))
A=T['A']
AL=((12,3,48,3,3),(3,48,3,3,12),(12,48,3,17,17))
GOAL=(12,48,3,3,3)
ALT=(3,3,48,3,12)
OTHER=(12,3,48,17,17)

def carrier(M):
    if M['kind']!='matching':raise ValueError('requires matching-type ternary edges')
    B=M['B'];L=B['L'];H=set(B['H']);P=M['P']
    if tuple(tuple(Z[i] for i in B['P']) for Z in zip(*P))!=AL:
        raise ValueError('requires the named two-leaf alignments')
    ghost=1+max(u for e in B['E'] for u in e)
    adj=defaultdict(list);links=[];rot=[];term={}
    def add(u,v,w,i):
        assert w and u!=v
        if u in H:term[u]=w
        if v in H:term[v]=w
        t=len(links);links.append((u,v,w,i))
        adj[u].append((v,t));adj[v].append((u,t))
    for i,e in enumerate(L):
        if M['minority'].get(i)==0:
            add(*e,M['low'][i]^P[i][0],i)
        if i not in M['ends']:continue
        U=M['ends'][i]
        if len(U)==1 or i not in M['rot']:
            c=U[0][0]
            if c:add(*e,P[i][c]^P[i][0],i)
            continue
        # The two incidences are deliberately NOT joined across a rotating e.
        for v,(c,W) in zip(e,U):
            if not c:continue
            w=P[i][c]^P[i][0]
            add(v,ghost,w,i)
            term[ghost]=w;rot.append((i,v,ghost,w));ghost+=1
    for v,J in adj.items():
        if v in term:assert len(J)==1;continue
        assert len(J) in (2,3) and not reduce(xor,(links[t][2] for _,t in J),0)
    cc={};groups={}
    for v in adj:
        if v in cc:continue
        cc[v]=v;Q=[v]
        for u in Q:
            for w,i in adj[u]:
                if w not in cc:cc[w]=v;Q.append(w)
        assert not reduce(xor,(term.get(u,0) for u in Q),0)
        groups[v]=tuple(sorted(Q))
    pins=(B['H'][1],B['H'][2])
    foot=B['H'][4] if B['H'][4] in term else None
    return dict(B=B,links=tuple(links),adj=dict(adj),cc=cc,groups=groups,
                term=term,rot=tuple(rot),pins=pins,foot=foot)

def path(K,a,b):
    if K['cc'].get(a)!=K['cc'].get(b) or a not in K['cc']:return None
    Q=deque([a]);pre={a:None}
    while Q:
        u=Q.popleft()
        if u==b:
            R=[]
            while pre[u] is not None:
                z,i=pre[u];x,y,w,j=K['links'][i]
                R.append((z,u,w,K['B']['L'][j]));u=z
            return tuple(reversed(R))
        for v,i in K['adj'][u]:
            if v not in pre:pre[v]=u,i;Q.append(v)

def a_only(M,K):
    """Sufficient with arbitrary rotations; exact at one rotation by #959."""
    B=M['B'];foot=K['foot'];root=K['cc']
    T=tuple(t for _,_,t,_ in K['rot'])+((foot,) if foot is not None else ())
    need={root[t] for t in T}
    pin=next((q for q in K['pins'] if root.get(q) in need),None)
    if pin is not None:
        t=next(t for t in T if root[t]==root[pin])
        return dict(kind='pinned',end=t,pin=pin,path=path(K,t,pin))
    active={i for u,v,w,i in K['links'] if root[u] in need}
    Z=[]
    for i,Q in enumerate(M['P']):
        if i in M['ends']:
            c=M['ends'][i][0][0]
            Z.append(Q[0] if i in active else Q[c])
        elif i in M['minority'] and i in active:Z.append(Q[0])
        else:Z.append(M['low'][i])
    Z=tuple(Z);A['check'](B,Z)
    assert tuple(Z[i] for i in B['P'])==GOAL
    return dict(kind='cover',Z=Z,six=A['matchings'](B,Z,A['cap'](GOAL)))

def one(M):
    if len(M.get('rot',()))!=1:raise ValueError('exact dichotomy needs one internal rotation')
    K=carrier(M);B=K['B'];f=K['foot'];R=K['rot'];pin=K['pins'];Q=K['cc']
    assert f is not None and K['term'][f]==18
    assert all(K['term'][p]==51 for p in pin)
    assert len(R) in (1,2) and all(Q[t]==Q[f] for _,_,t,_ in R)
    blocked=Q[pin[0]]==Q[f]
    assert blocked==(Q[pin[1]]==Q[f])
    group=K['groups'][Q[f]]
    branches=tuple(v for v in group if len(K['adj'][v])==3)
    edges=sum(len(K['adj'][v]) for v in group)//2
    cycle_rank=edges-len(group)+1
    leaves=tuple(v for v in group if v in K['term'])
    assert len(branches)==len(leaves)-2+2*cycle_rank
    W=a_only(M,K)
    assert (W['kind']=='pinned')==blocked
    if blocked and len(R)==1 and cycle_rank==0:
        a,b=branches;core=path(K,a,b)
        assert all(w==33 for u,v,w,e in core)
    return dict(blocked=blocked,carrier=K,branches=branches,cycle_rank=cycle_rank,
                leaves=leaves,witness=W)

def corridor_hits(M,K,Z):
    """For a true source with the alternative labeling OTHER, return
    new-mask hits in the incident-edge neighborhoods of blocked pin paths.
    """
    B=K['B'];A['check'](B,Z)
    if tuple(Z[i] for i in B['P'])!=OTHER:
        raise ValueError('requires the second labeling of (12)(13)')
    f=K['foot'];R={}
    for p in K['pins']:
        if f is None or K['cc'][p]!=K['cc'][f]:continue
        P=path(K,f,p);V={v for a,b,w,e in P for v in (a,b)}-set(B['H'])
        R[p]=tuple((e,Z[i]) for i,e in enumerate(B['L']) if set(e)&V and Z[i] not in M['D'][i])
        assert R[p]
    return R

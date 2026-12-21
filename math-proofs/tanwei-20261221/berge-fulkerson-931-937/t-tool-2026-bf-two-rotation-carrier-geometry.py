"""A483: minority-axis geometry and actual two-colour erasure of one
crossed-core orientation in the labelled #958/#959 box."""
from collections import defaultdict
from operator import xor
from functools import reduce
from pathlib import Path
from runpy import run_path
H=run_path(str(Path(__file__).with_name('t-tool-2026-bf-single-rotation-carrier.py')))
T=H['T'];A=H['A'];AL=H['AL'];GOAL=H['GOAL']

def network(M,a):
    if a not in range(3) or M['kind']!='matching':raise ValueError('named matching ternary box')
    B=M['B'];L=B['L'];P=M['P'];G=set(B['H'])
    if tuple(tuple(Z[i] for i in B['P']) for Z in zip(*P))!=AL:
        raise ValueError('fixed #958 alignment required')
    adj=defaultdict(list);term={};stub=[];root={};edges={}
    m=1+max(v for e in B['E'] for v in e)
    def add(u,v,d,e):
        assert d
        if u in G:term[u]=d
        if v in G:term[v]=d
        adj[u].append((v,d));adj[v].append((u,d))
        edges[u,v]=e
    for e,K in enumerate(L):
        if M['minority'].get(e)==a:add(*K,M['low'][e]^P[e][a],e)
        if e not in M['ends']:continue
        U=M['ends'][e]
        if len(U)==1 or e not in M['rot']:
            c=U[0][0]
            if c!=a:add(*K,P[e][c]^P[e][a],e)
        else:
            for v,(c,_) in zip(K,U):
                if c==a:continue
                d=P[e][c]^P[e][a]
                add(v,m,d,e);term[m]=d;stub.append(m);m+=1
    groups={}
    for v,J in adj.items():
        if v in term:assert len(J)==1
        else:assert len(J) in (2,3) and not reduce(xor,(w for u,w in J),0)
        if v in root:continue
        Q=[v];root[v]=v
        for u in Q:
            for w,_ in adj[u]:
                if w not in root:root[w]=v;Q.append(w)
        assert not reduce(xor,(term.get(u,0) for u in Q),0)
        groups[v]=tuple(sorted(Q))
    return dict(adj=dict(adj),term=term,stub=tuple(stub),root=root,groups=groups,
                edges=edges,forks=tuple(v for v,J in adj.items() if len(J)==3))

def uniform(M,a,N=None):
    """Try choosing named source a at every rotation, all other minority
    axes silent. A positive answer is a true cover, not only boundary data."""
    if N is None:N=network(M,a)
    B=M['B'];f=B['P'][4];F=B['H'][4];c=M['ends'][f][0][0]
    if c not in (0,2):raise ValueError('impossible last-port centre for this alignment')
    if c==2 and a!=0:return None
    pins={v for v in B['H'] if v in N['term']}
    force=N['stub']
    if c!=0:force=force+(F,);pins.remove(F)
    active={N['root'][v] for v in force}
    if any(N['root'][v] in active for v in pins):return None
    wanted={e for (u,v),e in N['edges'].items() if N['root'][u] in active}
    Z=[]
    for e,Q in enumerate(M['P']):
        if e in M['ends']:
            b=M['ends'][e][0][0]
            Z.append(Q[a] if e in wanted else Q[b])
        elif e in M['minority'] and e in wanted:Z.append(Q[a])
        else:Z.append(M['low'][e])
    Z=tuple(Z)
    A['check'](B,Z);assert tuple(Z[i] for i in B['P'])==GOAL
    return A['matchings'](B,Z,A['cap'](GOAL))

def two_without_forks(M):
    if len(M.get('rot',()))!=2:raise ValueError('two rotations required')
    N=tuple(network(M,a) for a in range(3))
    if any(K['forks'] for K in N):return None
    for a,K in enumerate(N):
        F=uniform(M,a,K)
        if F is not None:return a,F
    raise AssertionError('the fork-free two-rotation case must complete')

def kempe_path(B,Z,a,b,h,k):
    W={}
    for e,z in zip(B['L'],Z):
        if (z>>a^z>>b)&1:
            u,v=e;W.setdefault(u,[]).append(v);W.setdefault(v,[]).append(u)
    x=B['H'][h];y=B['H'][k]
    Q=[x];prev=None
    while Q[-1]!=y:
        U=tuple(v for v in W[Q[-1]] if v!=prev)
        if len(U)!=1 or U[0] in Q:raise ValueError('not the indicated real open route')
        prev=Q[-1];Q.append(U[0])
    assert len(W[y])==1
    return tuple(A['edge'](v,u) for v,u in zip(Q,Q[1:]))

def crossed_tree(M):
    """Exact disjoint Kempe paths in the r=1, four-terminal crossed tree."""
    Q=H['one'](M)
    if not Q['blocked'] or Q['cycle_rank'] or len(Q['carrier']['rot'])!=1:return None
    K=Q['carrier'];B=M['B'];f=K['foot'];p,q=K['pins']
    j,=tuple(h for h in (p,q) if sum(v in Q['branches'] for v in [u for u,_,_,_ in H['path'](K,f,h)])==1)
    near=B['H'].index(j)
    Z=tuple(U[0] for U in M['P'])
    L0=kempe_path(B,Z,1,4,4,near)
    L1=kempe_path(B,Z,0,5,1,2)
    assert L0==tuple(e for u,v,w,e in H['path'](K,f,j))
    assert L1==tuple(e for u,v,w,e in H['path'](K,p,q))
    F=tuple(z^(18 if e in L0 else 0)^(33 if e in L1 else 0) for e,z in zip(B['L'],Z))
    A['check'](B,F);b=tuple(F[i] for i in B['P'])
    cap=A['cap'](b)
    if near==2:assert b==(12,34,3,3,17) and cap is not None
    else:assert b==(12,48,17,3,17) and cap is None
    return dict(pin=near+1,paths=(L0,L1),boundary=b,
                six=None if cap is None else A['matchings'](B,F,cap))

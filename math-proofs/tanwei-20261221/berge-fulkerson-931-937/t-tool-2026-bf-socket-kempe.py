"""A486. Exact long-loop port elimination and a real two-route BF lift.
Dependency: A485 (then A480), in the same directory. Colours are bit masks.
"""
from itertools import combinations
from pathlib import Path
from runpy import run_path
P=run_path(str(Path(__file__).with_name('t-tool-2026-bf-projected-short-kempe.py')))
A=P['A']

def pair(u,v):
    assert u!=v
    return tuple(sorted((u,v)))

def involution(F):
    W={}
    for u,v in F:
        if u==v or u in W or v in W:
            raise ValueError('not a matching on labelled sockets')
        W[u]=v
        W[v]=u
    return W

def pairs(W):
    return tuple((u,v) for u,v in sorted(W.items()) if u<v)

def glue(W,u,v):
    """Install one forced local pair, contracting its fixed wires."""
    a,b=W[u],W[v]
    del W[u],W[v]
    if a!=v:
        W[a],W[b]=b,a

def reduce_ports(w,mod):
    """mod[id] = (actual phase-0 matching, actual phase-1 matching).
    Contract returns/common pairs without splitting synchronized phases.
    """
    W=dict(w)
    Q=dict(mod)
    while True:
        changed=False
        for k in sorted(Q):
            X,Y=Q[k]
            S=set(involution(X))
            assert S==set(involution(Y))
            I={u for u in S if W[u] in S}
            if I:
                def trace(M):
                    T=involution(M)
                    L=[]
                    for u in sorted(S-I):
                        v=T[u]
                        while v in I:
                            v=T[W[v]]
                        if u<v:
                            L.append((u,v))
                    assert set(involution(L))==S-I
                    return tuple(L)
                X,Y=trace(X),trace(Y)
                for u in I:del W[u]
                changed=True
            C=set(X)&set(Y)
            for u,v in sorted(C):glue(W,u,v)
            if C:
                X=tuple(e for e in X if e not in C)
                Y=tuple(e for e in Y if e not in C)
                changed=True
            if X:Q[k]=(X,Y)
            else:del Q[k]
        if not changed:return W,Q

def projected_model(G,h,a,b,free=None):
    """Start from the three-edge-coloured four-pole and a subset of allowed
    readout-phase cycles. A cycle is named by its minimum projected edge ID.
    """
    E=G['E'];c=G['c'];ports=tuple(sorted(G['ports']))
    assert len(ports)==4 and len({h,a,b})==3
    allE=set(range(len(E)))
    _,_,raw=P['components'](E,[i for i in allE if c[i]!=h])
    assert all(len(U)%2==0 for U in raw)
    R={min(U):tuple(sorted(U)) for U in raw}
    H=set(R) if free is None else set(free)
    assert H<=set(R)
    Q={}
    for k in sorted(H):
        U=R[k]
        Q[k]=tuple(tuple(sorted(pair(*E[i]) for i in U if c[i]==z)) for z in (a,b))
    S=set(ports)
    for X,Y in Q.values():
        for e in X:S.update(e)
    used={i for k in H for i in R[k]}
    cc,V,_=P['components'](E,[i for i in allE-used if c[i] in (h,a)])
    T=[]
    for U in V:
        K=tuple(sorted(set(U)&S))
        assert len(K) in (0,2)
        if K:T.append(K)
    W=involution(T)
    assert set(W)==S
    return W,Q,ports,R

def endpoint_pair(W,Q,ports,selected=()):
    M=dict(W);selected=set(selected)
    for k,(X,Y) in sorted(Q.items()):
        for u,v in (Y if k in selected else X):glue(M,u,v)
    assert set(M)==set(ports)
    return pairs(M)

def phase_router(W,Q,ports,budget=None):
    """Changed terminal pairing or exact rigidity, except if hard-branch
    budget is exhausted (then unknown). Only post-reduction >=6 modules
    are branched; after committing one, reduce again.
    """
    target=endpoint_pair(W,Q,ports)
    entry_W,entry_Q=W,Q
    visits=0
    def run(W,Q,F):
        nonlocal visits
        W,Q=reduce_ports(W,Q)
        if endpoint_pair(W,Q,ports)!=target:
            return 'changed',F
        hard=[k for k,(X,Y) in Q.items() if len(X)>2]
        if not hard:
            E=list(pairs(W));c=[4]*len(E);ids=[None]*len(E)
            for k,(X,Y) in sorted(Q.items()):
                assert len(X)==len(Y)==2
                E.extend(X+Y);c.extend((1,1,2,2));ids.extend((k,)*4)
            z=P['contact_switch'](dict(E=tuple(E),c=tuple(c),ports=ports,lift=tuple((i,) for i in range(len(E)))),4,1,2,maxlen=4)
            if not z['changed']:return 'rigid',()
            return 'changed',F+tuple(ids[U[0]] for U in z['flips'])
        if budget is not None and visits>=budget:return 'unknown',()
        visits+=1
        k=max(hard,key=lambda j:(len(Q[j][0]),-j));U=Q[k]
        T={j:M for j,M in Q.items() if j!=k}
        out='rigid'
        for t,M in enumerate(U):
            V=dict(W)
            for u,v in M:glue(V,u,v)
            s,F1=run(V,T,F+((k,) if t else ()))
            if s=='changed':return s,F1
            if s=='unknown':out='unknown'
        return out,()
    _,core=reduce_ports(W,Q)
    s,F=run(W,Q,())
    out=dict(status=s,phases=F,old=target,hard_branches=visits,
             reduced=tuple((k,2*len(X)) for k,(X,Y) in sorted(core.items())))
    if s=='changed':
        out['new']=endpoint_pair(entry_W,entry_Q,ports,F)
        assert out['new']!=target
    return out

def real_y(B,Z,y=3):
    assert y.bit_count()==2
    I=[i for i,z in enumerate(Z) if (z&y).bit_count()==1]
    assert not set(B['P'])&set(I)
    _,_,J=P['components'](B['L'],I)
    D={min(U):U for U in J}
    return D,{i:k for k,U in D.items() for i in U}

def requirements(Z,edge_ids,p,y,on_cycle):
    """Exact phase constraints to activate every edge of a specified
    physical path in the p readout, while independently flipping y cycles.
    Caller keeps the actual endpoint/order geometry. None = inconsistent.
    """
    assert p.bit_count()==y.bit_count()==2 and (p&y).bit_count()==1
    D={}
    for i in edge_ids:
        b=int((Z[i]&p).bit_count()!=1)
        if i not in on_cycle:
            if b:return None
            continue
        k=on_cycle[i]
        if k in D and D[k]!=b:return None
        D[k]=b
    return D

def clamped(B,Z,p=33,t=4,budget=None):
    """A=[13] literal masks. For each actual open p path, freeze the
    real {0,1} cycles that touch that path in a single {0,1} hue, and
    test the complete domain left for {1,t}. Returns a genuine six-cover
    on success. Rigidity refers only to these clamped domains.
    """
    assert tuple(Z[i] for i in B['P'])==P['AB']
    assert p in (17,33) and t in (4,8)
    M=P['paths'](B,Z,p)
    if M[2][0] not in (1,4):raise ValueError('p must pair port 3 to port 2 or 5')
    q=2|t
    if P['paths'](B,Z,q)[0][0]!=4:
        raise ValueError('initial q must pair port 1 to port 5')
    D,idx=real_y(B,Z)
    G,mapp=real_model_projection(B,Z,t,2,D,idx)
    domains=[]
    for E in dict.fromkeys(M[j][1] for j in M):
        L=requirements(Z,E,p,3,idx)
        assert L is not None and not any(L.values())
        free={k for k,v in mapp.items() if v not in L}
        W,Q,ports,_=projected_model(G,t,2,1,free)
        R=phase_router(W,Q,ports,budget)
        domains.append(dict(p_path=E,frozen=tuple(sorted(L)),free=tuple(sorted(free)),answer=R))
        if R['status']!='changed':continue
        ids=tuple(mapp[k] for k in R['phases'])
        O=tuple((3,D[k]) for k in ids)
        F=P['changed'](B,Z,O)
        assert any(W==E for _,W in P['paths'](B,F,p).values())
        K=P['paths'](B,F,q)
        assert K[0][0]!=4
        op=O+((p,E),(q,K[0][1]))
        J=P['changed'](B,Z,op)
        bd=tuple(J[i] for i in B['P']);ca=A['cap'](bd)
        assert ca is not None
        return dict(status='cap',operations=op,boundary=bd,six=A['matchings'](B,J,ca),domains=domains)
    return dict(status=('unknown' if any(U['answer']['status']=='unknown' for U in domains) else 'clamp_rigid'),
                domains=domains)


def real_model_projection(B,Z,h,a,D,idx):
    G=P['projection'](B,Z,3|h)
    b=3^a
    _,_,_,raw=projected_model(G,h,a,b)
    mapp={}
    for k,U in raw.items():
        S={idx[e] for i in U for e in G['lift'][i]}
        assert len(S)==1
        mapp[k]=S.pop()
    assert len(set(mapp.values()))==len(mapp)
    return G,mapp

def coupled_router(models):
    """Two exact four-socket models, each (W,Q,ports,excluded_pairing);
    equal IDs always mean the same phase. Only branch on IDs surviving
    in both reduced channels, then independent phase_router is exact.
    """
    assert len(models)==2
    visits=[0,0]
    def run(models,S):
        M=[]
        for W,Q,V,bad in models:
            W,Q=reduce_ports(W,Q)
            M.append((W,Q,V,bad))
        base=tuple(endpoint_pair(W,Q,V) for W,Q,V,bad in M)
        if all(p!=m[3] for p,m in zip(base,M)):return S
        shared=set(M[0][1])&set(M[1][1])
        if not shared:
            U=list(S)
            for p,(W,Q,V,bad) in zip(base,M):
                if p!=bad:continue
                R=phase_router(W,Q,V)
                visits[1]+=R['hard_branches']
                if R['status']!='changed':return None
                U.extend(R['phases'])
            return tuple(U)
        k=max(shared,key=lambda j:(sum(len(Q[j][0]) for _,Q,_,_ in M),-j))
        visits[0]+=1
        for t in (0,1):
            N=[]
            for W,Q,V,bad in M:
                F=dict(W)
                for a,b in Q[k][t]:glue(F,a,b)
                N.append((F,{j:H for j,H in Q.items() if j!=k},V,bad))
            out=run(N,S+((k,) if t else ()))
            if out is not None:return out
        return None
    core=[]
    for W,Q,V,bad in models:
        _,H=reduce_ports(W,Q)
        core.append(tuple((k,2*len(X)) for k,(X,Y) in sorted(H.items())))
    S=run(models,())
    out=dict(status='rigid' if S is None else 'changed',phases=S,
             shared_branches=visits[0],hard_branches=visits[1],reduced=tuple(core))
    if S is not None:
        out['routes']=tuple(endpoint_pair(W,Q,V,S) for W,Q,V,_ in models)
        assert all(p!=m[3] for p,m in zip(out['routes'],models))
    return out

def coupled(B,Z,z=32,t=4):
    """Exact for the actual {0,1}-closed-cycle domain, then the selected
    (0,z),(1,t) open switches. The two actual beta paths may both move.
    """
    assert z in (16,32) and t in (4,8)
    assert tuple(Z[i] for i in B['P'])==P['AB']
    D,idx=real_y(B,Z)
    H=B['H']
    specs=((z,1,((H[2],H[3]),(H[1],H[4]))),(t,2,((H[0],H[4]),(H[1],H[3]))))
    M=[]
    for h,a,bad in specs:
        G,mapp=real_model_projection(B,Z,h,a,D,idx)
        W,Q,V,_=projected_model(G,h,a,3^a)
        M.append((W,{mapp[k]:U for k,U in Q.items()},V,tuple(sorted(pair(*e) for e in bad))))
    R=coupled_router(M)
    if R['status']=='rigid':
        R['status']='no_cap_in_domain'
        return R
    O=tuple((3,D[k]) for k in R['phases'])
    F=P['changed'](B,Z,O)
    p=1|z;q=2|t
    rp,E=P['paths'](B,F,p)[2]
    rq,V=P['paths'](B,F,q)[0]
    assert rp in (1,4) and rq in (1,3)
    op=O+((p,E),(q,V))
    J=P['changed'](B,Z,op)
    bd=tuple(J[i] for i in B['P']);ca=A['cap'](bd)
    assert ca is not None
    return dict(R,status='cap',operations=op,boundary=bd,six=A['matchings'](B,J,ca))

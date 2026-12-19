#!/usr/bin/env python3
"""Bounded-treewidth solver for one common Dirichlet voltage level.
Input JSON: n, edges (middle simple connected graph), low, high, marked.
Optional order (a vertex elimination permutation) controls decomposition width.
Output: exact positive rational weights or infeasible. No weight-box variant.
Only standard library. Set compress=false to keep every partition for audit.
"""
import json
import sys
from collections import defaultdict, deque
from fractions import Fraction as F


def reached(adj, root, allowed):
    seen={root}
    Q=deque(seen)
    while Q:
        v=Q.popleft()
        for u in adj[v]:
            if u in allowed and u not in seen:
                seen.add(u)
                Q.append(u)
    return seen


def canonical(p):
    lab={}
    return tuple(-1 if a<0 else lab.setdefault(a,len(lab)) for a in p)


def join_partition(p,q):
    r=list(p)
    first={}
    for j,b in enumerate(q):
        if b<0:
            continue
        if b in first:
            i=first[b]
            x,y=r[i],r[j]
            if x!=y:
                r=[x if a==y else a for a in r]
        else:
            first[b]=j
    return canonical(r)


def cutrow(p):
    """Cut-incidence row; first vertex fixes which side names the cut."""
    U=[a for a in p if a>=0]
    anchor=U[0]
    areas={}
    for j,a in enumerate(U[1:]):
        if a!=anchor:
            areas[a]=areas.get(a,0)|(1<<j)
    positions=[0]
    for b in areas.values():
        positions+=[x|b for x in positions]
    return sum(1<<i for i in positions)


def reduce_table(tab):
    buckets={}
    keep={}
    for (labels,flags,p),w in tab.items():
        piv=buckets.setdefault((labels,flags),{})
        row=cutrow(p)
        while row:
            k=row.bit_length()
            if k in piv:
                row^=piv[k]
            else:
                piv[k]=row
                keep[(labels,flags,p)]=w
                break
    return keep


def introduce(b,T,v,marked):
    i=sum(x<v for x in b)
    Q={}
    for (labels,flags,p),w in T.items():
        for side in ((1,) if v in marked else (0,1,2)):
            y=-1 if side==1 else max(p)+1
            key=(labels[:i]+(side,)+labels[i:],
                 flags[:i]+(0,)+flags[i:],
                 canonical(p[:i]+(y,)+p[i:]))
            Q.setdefault(key,w|(side<<(2*v)))
    return tuple(sorted(b+(v,))),Q


def forget(b,T,v):
    i=b.index(v)
    Q={}
    for (labels,flags,p),w in T.items():
        if labels[i]==1 and flags[i] not in (0,3):
            continue
        if labels[i]!=1 and p.count(p[i])==1:
            continue
        key=(labels[:i]+labels[i+1:], flags[:i]+flags[i+1:],
             canonical(p[:i]+p[i+1:]))
        Q.setdefault(key,w)
    return tuple(x for x in b if x!=v),Q


def apply_edge(T,i,j):
    Q={}
    for (lab,fl,p),w in T.items():
        a,b=lab[i],lab[j]
        if a==b and a!=1:
            x,y=p[i],p[j]
            if x!=y:
                p=canonical(tuple(x if z==y else z for z in p))
        elif a==1 and b!=1 or b==1 and a!=1:
            k,s=(i,b) if a==1 else (j,a)
            f=fl[k]|(1 if s==0 else 2)
            fl=fl[:k]+(f,)+fl[k+1:]
        Q.setdefault((lab,fl,p),w)
    return Q


def join(left,right):
    by=defaultdict(list)
    for (lab,f,p),w in right.items():
        by[lab].append((f,p,w))
    out={}
    for (lab,f,p),w in left.items():
        for g,q,z in by[lab]:
            key=(lab,tuple(a|b for a,b in zip(f,g)),join_partition(p,q))
            out.setdefault(key,w|z)
    return out


def elimination(adj,order=None):
    A=[set(v) for v in adj]
    n=len(A)
    active=set(range(n))
    if order is not None and sorted(order)!=list(range(n)):
        raise ValueError("order must be a full vertex permutation")
    order_done=[]
    later={}
    for i in range(n):
        v=min(active,key=lambda u:(len(A[u]),u)) if order is None else order[i]
        S=A[v]
        later[v]=set(S)
        active.remove(v)
        for u in S:
            A[u].discard(v)
            A[u].update(S-{u})
        order_done.append(v)
    return order_done,later


def dirichlet(adj,fixed):
    """Exact unit-conductance solve with arbitrary fixed boundary values."""
    U=[v for v in range(len(adj)) if v not in fixed]
    p={u:i for i,u in enumerate(U)}
    k=len(U)
    A=[[F(0)]*(k+1) for _ in U]
    for i,u in enumerate(U):
        A[i][i]=F(len(adj[u]))
        for v in adj[u]:
            if v in p:
                A[i][p[v]]-=1
            else:
                A[i][-1]+=fixed[v]
    for j in range(k):
        if not A[j][j]:
            raise AssertionError("nonpositive Dirichlet pivot")
        A[j]=[x/A[j][j] for x in A[j]]
        for i in range(j+1,k):
            if A[i][j]:
                f=A[i][j]
                A[i]=[x-f*y for x,y in zip(A[i],A[j])]
    sol=[F(0)]*k
    for i in reversed(range(k)):
        sol[i]=A[i][-1]-sum((A[i][j]*sol[j] for j in range(i+1,k)),F(0))
    return [fixed[i] if i in fixed else sol[p[i]] for i in range(len(adj))]


def realize(n,E,side,lo,hi,adj):
    a=dirichlet(adj,{v:F(1) if v==hi else F(1,2)
                     for v in range(n) if side[v]!=2 or v==hi})
    b=dirichlet(adj,{v:F(0) if v==lo else F(1,2)
                     for v in range(n) if side[v]!=0 or v==lo})
    h=[b[v] if s==0 else a[v] if s==2 else F(1,2) for v,s in enumerate(side)]
    levels={s:i for i,s in enumerate(sorted(set(h)))}
    h=[F(levels[x],len(levels)-1) for x in h]
    H=[[] for _ in range(n)]
    L=[[] for _ in range(n)]
    for j,(u,v) in enumerate(E):
        if h[u]<h[v]:
            u,v=v,u
        if h[u]>h[v]:
            H[v].append((u,j))
            L[u].append((v,j))
    assert all(bool(H[v])==bool(L[v]) for v in range(n) if v not in (lo,hi))
    f=[0]*len(E)
    for j,(u,v) in enumerate(E):
        if h[u]==h[v]:
            continue
        if h[u]<h[v]:
            u,v=v,u
        f[j]+=1
        while u!=hi:
            u,k=H[u][0]
            f[k]+=1
        while v!=lo:
            v,k=L[v][0]
            f[k]+=1
    W=[F(f[j])/abs(h[u]-h[v]) if h[u]!=h[v] else F(1)
       for j,(u,v) in enumerate(E)]
    return h,W


def analyze(spec):
    n=spec["n"]
    lo,hi=spec["low"],spec["high"]
    E=[tuple(e) for e in spec["edges"]]
    marked=set(spec["marked"])
    if not isinstance(n,int) or n<2 or not 0<=lo<n or not 0<=hi<n or lo==hi:
        raise ValueError("invalid graph size or boundaries")
    if any(not 0<=v<n for v in marked):
        raise ValueError("invalid marked vertex")
    adj=[set() for _ in range(n)]
    for u,v in E:
        if not 0<=u<n or not 0<=v<n or v==u or v in adj[u]:
            raise ValueError("invalid or repeated edge")
        adj[u].add(v);adj[v].add(u)
    U=set(range(n))
    if reached(adj,lo,U)!=U:
        raise ValueError("middle graph must be connected")
    raw_order=spec.get("order")
    if raw_order is not None and sorted(raw_order)!=list(range(n)):
        raise ValueError("order must be a full vertex permutation")
    if marked.isdisjoint(reached(adj,hi,U-{lo})):
        mode="boundary-low"
    elif marked.isdisjoint(reached(adj,lo,U-{hi})):
        mode="boundary-high"
    elif lo in marked or hi in marked:
        return {"feasible":False,"reason":"marked endpoints cannot share a level"}
    else:
        mode="interior"
    if mode!="interior":
        h=dirichlet(adj,{lo:F(0),hi:F(1)})
        return {"feasible":True,"mode":mode,"potentials":list(map(str,h)),
                "weights":["1"]*len(E)}

    low_set=reached(adj,lo,U-marked)
    if hi not in low_set:
        high_set=reached(adj,hi,U-marked)
        if any(bool(adj[v]&low_set)!=bool(adj[v]&high_set) for v in marked):
            return {"feasible":False,"reason":"a marked separator vertex sees one terminal side only"}
        side=[0 if v in low_set else 2 if v in high_set else 1 for v in range(n)]
        h,W=realize(n,E,side,lo,hi,adj)
        return {"feasible":True,"mode":"marked-separator","side":side,
                "potentials":list(map(str,h)),"weights":list(map(str,W))}

    order,later=elimination(adj,raw_order)
    B=tuple(sorted((lo,hi)))
    lab=tuple(0 if x==lo else 2 for x in B)
    base={(lab,(0,0),(0,0)):2<<(2*hi)}
    position={v:i for i,v in enumerate(order)}
    children=defaultdict(list)
    own=defaultdict(list)
    for u,v in E:
        own[min((u,v),key=position.__getitem__)].append((u,v))
    T={}
    stats={"width":0,"states_peak_before_reduction":0,"rank_discarded":0,
           "joins":0,"elimination_width":max(map(len,later.values()))}

    def trim(t):
        stats["states_peak_before_reduction"]=max(stats["states_peak_before_reduction"],len(t))
        q=reduce_table(t) if spec.get("compress",True) and t else t
        stats["rank_discarded"]+=len(t)-len(q)
        return q

    def lift(b,t,c):
        for v in sorted(set(b)-set(c)):
            b,t=forget(b,t,v);t=trim(t)
        for v in sorted(set(c)-set(b)):
            b,t=introduce(b,t,v,marked);t=trim(t)
        assert b==c
        return t

    for v in order+[None]:
        if v is None:
            bag=B
        else:
            bag=tuple(sorted(set(B)|{v}|later[v]))
        stats["width"]=max(stats["width"],len(bag)-1)
        table=lift(B,base,bag)
        for c in children[v]:
            b,t=T.pop(c)
            table=trim(join(table,lift(b,t,bag)));stats["joins"]+=1
        for u,w in own[v]:
            table=trim(apply_edge(table,bag.index(u),bag.index(w)))
        if v is not None:
            T[v]=bag,table
            parent=min(later[v],key=position.__getitem__) if later[v] else None
            children[parent].append(v)
    if not table:
        return {"feasible":False,"stats":stats}
    trace=next(iter(table.values()))
    side=[(trace>>(2*v))&3 for v in range(n)]
    assert marked.issubset({v for v in range(n) if side[v]==1})
    h,W=realize(n,E,side,lo,hi,adj)
    R=[F(0)]*n
    for (u,v),x in zip(E,W):
        R[u]+=x*(h[u]-h[v]);R[v]-=x*(h[u]-h[v])
    assert not any(R[v] for v in range(n) if v not in (lo,hi))
    assert len({h[v] for v in marked})<=1 and min(W)>0
    return {"feasible":True,"mode":"interior","side":side,"stats":stats,
            "potentials":list(map(str,h)),"weights":list(map(str,W))}


if __name__=="__main__":
    if sys.argv[1:]==["--example"]:
        print(json.dumps({"n":4,"edges":[[0,2],[2,1],[0,3],[3,1]],
                          "low":0,"high":1,"marked":[2,3]},indent=2))
    else:
        print(json.dumps(analyze(json.load(sys.stdin)),indent=2))

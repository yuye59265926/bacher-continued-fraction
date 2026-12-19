#!/usr/bin/env python3
"""Build rational conductances for a specified weak order of Dirichlet voltages.
Standard library only. Input: n, edges (undirected), low, high, levels.
levels are exact integers or rational strings describing the desired weak
order. Rank-normalize to [0,1] unless preserve_values=true, which instead
requires actual voltages with low=0, high=1. Every vertex must connect to
one of the boundary vertices. Output weights in corresponding edge order.
One-sided interior vertex is an exact rejection witness for that order only.
This is not a search over unknown orders or an optimization over weights.
"""
import json
import sys
from collections import deque
from fractions import Fraction as F


def analyze(spec):
    n=spec["n"]
    low=spec["low"]
    high=spec["high"]
    if not isinstance(n,int) or n<2 or not 0<=low<n or not 0<=high<n or low==high:
        raise ValueError("invalid graph size or boundary")
    edges=[tuple(e) for e in spec["edges"]]
    E=[[] for _ in range(n)]
    used=set()
    for i,(u,v) in enumerate(edges):
        if not 0<=u<n or not 0<=v<n or u==v:
            raise ValueError("invalid graph edge")
        p=tuple(sorted((u,v)))
        if p in used:
            raise ValueError("repeated edge")
        used.add(p)
        E[u].append((v,i))
        E[v].append((u,i))
    reached={low,high}
    Q=deque(reached)
    while Q:
        u=Q.popleft()
        for v,_ in E[u]:
            if v not in reached:
                reached.add(v)
                Q.append(v)
    if len(reached)!=n:
        raise ValueError("a component contains neither boundary vertex")
    levels=spec["levels"]
    if len(levels)!=n or any(isinstance(x,(float,bool)) for x in levels):
        raise ValueError("give one exact level per vertex")
    levels=list(map(F,levels))
    if levels[low]!=min(levels) or levels[high]!=max(levels) or levels[low]==levels[high]:
        raise ValueError("terminal levels must be distinct bottom and top")
    z=sorted(set(levels))
    if spec.get("preserve_values",False):
        if z[0]!=0 or z[-1]!=1:
            raise ValueError("preserved terminal voltages must be 0 and 1")
        h=levels
    else:
        ranks={v:F(i,len(z)-1) for i,v in enumerate(z)}
        h=[ranks[v] for v in levels]
    H=[[(v,j) for v,j in E[u] if h[v]>h[u]] for u in range(n)]
    L=[[(v,j) for v,j in E[u] if h[v]<h[u]] for u in range(n)]
    for u in range(n):
        if u not in (low,high) and bool(H[u])!=bool(L[u]):
            return {"feasible":False,"vertex":u,"has_higher":bool(H[u]),
                    "has_lower":bool(L[u]),"potentials":list(map(str,h))}
    flow=[0]*len(edges)
    for j,(u,v) in enumerate(edges):
        if h[u]==h[v]:
            continue
        if h[u]<h[v]:
            u,v=v,u
        flow[j]+=1
        while u!=high:
            u,k=H[u][0]
            flow[k]+=1
        while v!=low:
            v,k=L[v][0]
            flow[k]+=1
    weights=[F(flow[j])/abs(h[u]-h[v]) if h[u]!=h[v] else F(1)
             for j,(u,v) in enumerate(edges)]
    if any(w<=0 for w in weights):
        raise AssertionError("nonpositive constructed weight")
    if any(sum((weights[j]*(h[u]-h[v]) for v,j in E[u]),F(0))
           for u in range(n) if u not in (low,high)):
        raise AssertionError("internal Kirchhoff equation failed")
    return {"feasible":True,"weights":list(map(str,weights)),
            "potentials":list(map(str,h)),"descending_flow":flow}


if __name__=="__main__":
    if sys.argv[1:]==["--example"]:
        obj={"n":5,"low":0,"high":4,
             "edges":[[0,1],[1,4],[0,2],[2,4],[1,2],[2,3]],
             "levels":[0,1,2,2,3]}
        print(json.dumps(obj,indent=2))
    else:
        print(json.dumps(analyze(json.load(sys.stdin)),indent=2))

#!/usr/bin/env python3
"""Exact positive / structural-zero tests for an independent-weight rank flag.
CLI: python3 flag_seam_witness.py < input.json. No nonstandard dependencies.
Input (zero-based):
  {"graph":{"n":4,"groups":[[[0,1]],[[0,2],[1,2],[0,3],[1,3]],[[2,3]]]},
   "interval":[0,1]}
or {"start_dim":1,"middle":[{"d":1,"rows":[[0,1],[1,1]]}],
    "final":{"d":0,"rows":[[0,1]]}}
A stage row has old-width coefficients, then d new coefficients. Use integers
or rational strings. Each row has its own independently adjustable weight.
Graph interval [a,b] is inclusive, with final group b+1; use "all" for
one common weighting that witnesses every generically positive interval.
Output selected_rows at each middle stage get weight 1; other middle rows get
positive_unselected_weight. Start / final and outside interval have weight 1.
This detects identical zero versus generic positivity, not positivity for
all weights. All reported residuals are linear, not the quadratic trace.
"""
import json
import sys
from collections import deque
from fractions import Fraction as F


def dot(a,b):
    return sum((x*y for x,y in zip(a,b)), F(0))


def solve(a,b):
    """Unique square solution; [] solves the dimension-zero system."""
    n=len(a)
    z=[list(map(F,r))+[F(s)] for r,s in zip(a,b)]
    for j in range(n):
        k=next((i for i in range(j,n) if z[i][j]), None)
        if k is None:
            raise ValueError("singular square solve")
        z[j],z[k]=z[k],z[j]
        q=z[j][j]
        z[j]=[c/q for c in z[j]]
        for i in range(n):
            if i!=j and z[i][j]:
                q=z[i][j]
                z[i]=[u-q*v for u,v in zip(z[i],z[j])]
    return tuple(r[-1] for r in z)


class Span:
    def __init__(self):
        self.pivots={}

    def add(self,v):
        v=list(map(F,v))
        for j,b in sorted(self.pivots.items()):
            if v[j]:
                q=v[j]
                v=[x-q*y for x,y in zip(v,b)]
        j=next((i for i,x in enumerate(v) if x),None)
        if j is None:
            return False
        q=v[j]
        self.pivots[j]=[x/q for x in v]
        return True


class Stage:
    def __init__(self, old, d, rows):
        if not isinstance(d,int) or d<0:
            raise ValueError("invalid new dimension")
        if any(len(r)!=old+d for r in rows):
            raise ValueError("row length does not equal old+new width")
        if any(isinstance(v,(float,bool)) for r in rows for v in r):
            raise ValueError("use integers or rational strings")
        self.d=d
        data=[tuple(map(F,r)) for r in rows]
        self.N=[r[:old] for r in data]
        self.D=[r[old:] for r in data]
        V=Span()
        self.B=tuple(i for i,r in enumerate(self.D) if V.add(r))
        if len(self.B)!=d:
            raise ValueError("new-coordinate columns are not independent")
        self.J=[i for i in range(len(rows)) if i not in self.B]
        dt=list(zip(*(self.D[i] for i in self.B)))
        self.A={j:solve(dt,self.D[j]) for j in self.J}
        self.R={
            j:tuple(self.N[j][k]-dot(self.A[j],[self.N[i][k] for i in self.B])
                    for k in range(old)) for j in self.J}
        self.G=[[] for _ in rows]
        for j in self.J:
            for i,c in zip(self.B,self.A[j]):
                if c:
                    self.G[i].append(j)
                    self.G[j].append(i)

    def interpolate(self,x,B):
        u=solve([self.D[i] for i in B],[-dot(self.N[i],x) for i in B])
        return x+u

    def weighted(self,x,B,t):
        chosen=set(B)
        W=[F(1) if i in chosen else t for i in range(len(self.D))]
        return self.with_weights(x,W)

    def with_weights(self,x,W):
        C=[[sum((w*v[j]*v[k] for w,v in zip(W,self.D)),F(0))
            for k in range(self.d)] for j in range(self.d)]
        nx=[dot(r,x) for r in self.N]
        b=[-sum((w*v[j]*a for w,v,a in zip(W,self.D,nx)),F(0))
           for j in range(self.d)]
        return x+solve(C,b)

    def step(self,records):
        """Each record is (realized vector, original coordinate, basis path)."""
        seeds={}
        for j in self.J:
            hit=next((k for k,(x,_,_) in enumerate(records) if dot(self.R[j],x)),None)
            if hit is not None:
                seeds[j]=hit
        prev={j:None for j in seeds}
        todo=deque(seeds)
        seen_base=[]
        basic=set(self.B)
        while todo:
            i=todo.popleft()
            if i in basic:
                seen_base.append(i)
            for j in self.G[i]:
                if j not in prev:
                    prev[j]=i
                    todo.append(j)
        candidates=[(r,self.B) for r in records]
        for b in seen_base:
            p=[b]
            while prev[p[-1]] is not None:
                p.append(prev[p[-1]])
            # p goes basic, nonbase, basic, ..., active nonbase.
            B=tuple(sorted((basic-set(p[::2]))|set(p[1::2])))
            candidates.append((records[seeds[p[-1]]],B))
        V=Span()
        result=[]
        for (x,i,history),B in candidates:
            z=self.interpolate(x,B)
            if V.add(z):
                result.append((z,i,history+(B,)))
        if len(result)!=len(records)+len(seen_base):
            raise AssertionError("fundamental-path span dimension mismatch")
        return result

    def obstruction(self,x):
        for j,r in self.R.items():
            z=dot(r,x)
            if z:
                return j,z
        return None


def unit(d,i):
    return tuple(F(j==i) for j in range(d))


def cascade_test(start_dim,middle,final):
    """Separate and construct a strictly positive rational witness if one exists."""
    if not isinstance(start_dim,int) or start_dim<0:
        raise ValueError("invalid start dimension")
    width=start_dim
    stages=[]
    for s in middle:
        L=Stage(width,s["d"],s["rows"])
        stages.append(L)
        width+=L.d
    end=Stage(width,final["d"],final["rows"])
    records=[(unit(start_dim,i),i,()) for i in range(start_dim)]
    sizes=[len(records)]
    for L in stages:
        records=L.step(records)
        sizes.append(len(records))
    for x,i,bases in records:
        if end.obstruction(x):
            for k in range(1,sum(L.d for L in stages)+2):
                t=F(1,k)
                z=unit(start_dim,i)
                for L,B in zip(stages,bases):
                    z=L.weighted(z,B,t)
                obs=end.obstruction(z)
                if obs:
                    j,r=obs
                    return {"identically_zero":False,"span_dimensions":sizes,
                            "witness":{"start_coordinate":i,
                                       "selected_rows":[list(B) for B in bases],
                                       "positive_unselected_weight":str(t),
                                       "final_row":j,"final_residual":str(r),
                                       "positive_weight_trials":k}}
            raise AssertionError("degree bound failed to give a witness")
    return {"identically_zero":True,"span_dimensions":sizes,"witness":None}


def graph_cascade(n,groups,interval):
    """Convert graphic incidence columns by exact orthogonal append (no sqrt)."""
    if not isinstance(n,int) or n<1:
        raise ValueError("invalid vertex count")
    a,b=interval
    if not 0<=a<=b<len(groups)-1:
        raise ValueError("invalid seam interval")
    layers=[]
    vectors=[]
    for edges in groups[:b+2]:
        base=[]
        R=[]
        for u,v in edges:
            if not 0<=u<n or not 0<=v<n or u==v:
                raise ValueError("invalid loop or endpoint")
            r=tuple(F((i==u)-(i==v)) for i in range(n))
            R.append(r)
            r=list(r)
            for q in vectors:
                c=dot(r,q)/dot(q,q)
                if c:
                    r=[x-c*y for x,y in zip(r,q)]
            if any(r):
                base.append(tuple(r))
                vectors.append(tuple(r))
        layers.append((base,R))
    start=len(layers[a][0])
    directions=list(layers[a][0])
    data=[]
    for base,R in layers[a+1:b+2]:
        directions.extend(base)
        data.append({"d":len(base),"rows":[[dot(r,q) for q in directions] for r in R]})
    return start,data[:-1],data[-1]


def simultaneous_graph_test(n,groups):
    """One positive rational graph weighting good at all attainable seams."""
    W=[[F(1)]*len(g) for g in groups]
    active=[]
    zero=[]
    blend_trials=[]

    def positive(item,weights):
        a,b,q,stages,end=item
        for i in range(q):
            x=unit(q,i)
            for j,L in zip(range(a+1,b+1),stages):
                x=L.with_weights(x,weights[j])
            if end.obstruction(x):
                return True
        return False

    for a in range(len(groups)-1):
        for b in range(a,len(groups)-1):
            q,M,E=graph_cascade(n,groups,(a,b))
            ans=cascade_test(q,M,E)
            if ans["identically_zero"]:
                zero.append([a,b]);continue
            p=q
            stages=[]
            for s in M:
                stages.append(Stage(p,s["d"],s["rows"]));p+=s["d"]
            item=(a,b,q,stages,Stage(p,E["d"],E["rows"]))
            if not positive(item,W):
                Q=[row[:] for row in W]
                witness=ans["witness"]
                t=F(witness["positive_unselected_weight"])
                for j,B in zip(range(a+1,b+1),witness["selected_rows"]):
                    Q[j]=[F(1) if i in B else t for i in range(len(groups[j]))]
                keep=active+[item]
                degree=sum(L.d for I in keep for L in I[3])
                for k in range(1,degree+2):
                    trial=[[u+(v-u)/k for u,v in zip(w,z)] for w,z in zip(W,Q)]
                    if all(positive(I,trial) for I in keep):
                        W=trial;blend_trials.append([[a,b],k]);break
                else:
                    raise AssertionError("simultaneous degree bound failed")
            active.append(item)
    return {"positive_intervals":[[I[0],I[1]] for I in active],
            "identically_zero_intervals":zero,
            "edge_weights":[list(map(str,row)) for row in W],
            "blend_trials":blend_trials}

def analyze(data):
    if "graph" in data:
        g=data["graph"]
        if data["interval"]=="all":
            return simultaneous_graph_test(g["n"],g["groups"])
        return cascade_test(*graph_cascade(g["n"],g["groups"],data["interval"]))
    return cascade_test(data["start_dim"],data["middle"],data["final"])


if __name__=="__main__":
    json.dump(analyze(json.load(sys.stdin)),sys.stdout,indent=2)
    print()

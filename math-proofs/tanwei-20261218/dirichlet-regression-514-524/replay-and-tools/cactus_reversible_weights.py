#!/usr/bin/env python3
"""Exact inverse vector Dirichlet feasibility on interior cactus graphs.
JSON: points (rational tuples), edges, boundary (list of fixed vertex IDs).
Outcome weights are in input edge order. Boundary-boundary weights set to 1.
The algorithm uses only vertex-local Fourier--Motzkin, bridge scaling and
cycle ratio intervals. Set mode="unicyclic_margin" for the exact infimum
of reciprocal asymmetry on a graph with one interior cycle total.
Not a general-purpose high-degree LP solver.
"""
import json
import sys
from fractions import Fraction as F


class Infeasible(Exception):
    pass


def simplify(rows):
    out={}
    for a,b,s in rows:
        c=next((abs(x) for x in a if x),None)
        if c is None:
            if b>0 or (b==0 and s):
                raise Infeasible()
            continue
        a=tuple(x/c for x in a);b=b/c
        out[a]=max(out.get(a,(b,s)),(b,s))
    return [(a,b,s) for a,(b,s) in out.items()]


def without(a,j):
    return a[:j]+a[j+1:]


def equal_pivot(rows,j):
    W={(a,b) for a,b,s in rows if not s}
    return next(((a,b) for a,b,s in rows if not s and a[j]
                 and (tuple(-c for c in a),-b) in W),None)


def eliminate(rows,j,eq=None):
    if eq is not None:
        a,b=eq
        Z=[]
        for q,r,s in rows:
            f=q[j]/a[j]
            Z.append((without(tuple(x-f*y for x,y in zip(q,a)),j),r-f*b,s))
        return simplify(Z)
    P=[];N=[];Z=[]
    for a,b,s in rows:
        if a[j]>0:
            P.append((a,b,s))
        elif a[j]<0:
            N.append((a,b,s))
        else:
            Z.append((without(a,j),b,s))
    for a,b,s in P:
        for p,q,t in N:
            x=a[j];y=-p[j]
            Z.append((without(tuple(y*u+x*v for u,v in zip(a,p)),j),y*b+x*q,s or t))
    return simplify(Z)


def fm(rows,n,keep=None):
    rows=simplify(rows)
    variables=list(range(n))
    saved=[]
    while len(variables)>int(keep is not None):
        J=[j for j,v in enumerate(variables) if v!=keep]
        def cost(j):
            p=sum(a[j]>0 for a,_,_ in rows)
            q=sum(a[j]<0 for a,_,_ in rows)
            return p*q
        piv={j:equal_pivot(rows,j) for j in J}
        j=min(J,key=lambda i:(piv[i] is None,cost(i)))
        if keep is None:
            saved.append((tuple(variables),rows,j))
        rows=eliminate(rows,j,piv[j])
        variables.pop(j)
    if keep is not None:
        low=F(0);high=None
        so=True;to=True
        for (a,),b,s in rows:
            u=b/a
            if a>0:
                if u>low: low,so=u,s
                elif u==low: so|=s
            else:
                if high is None or u<high: high,to=u,s
                elif u==high: to|=s
        if high is not None and (low>high or (low==high and (so or to))):
            raise Infeasible()
        if high==low and low>0:
            return low,high
        if (not so) or (high is not None and not to):
            raise AssertionError("non-singleton positive cone projection should be open")
        return low,high
    x={}
    for V,R,j in reversed(saved):
        lo=hi=None;ls=hs=False
        for a,b,s in R:
            if not a[j]: continue
            z=(b-sum((a[k]*x[v] for k,v in enumerate(V) if k!=j),F(0)))/a[j]
            if a[j]>0:
                if lo is None or z>lo: lo,ls=z,s
                elif z==lo: ls|=s
            else:
                if hi is None or z<hi: hi,hs=z,s
                elif z==hi: hs|=s
        if lo is not None and hi is not None:
            if lo>hi or (lo==hi and (ls or hs)):
                raise AssertionError("FM reverse substitution failed")
            z=(lo+hi)/2
        elif lo is not None: z=lo+1
        elif hi is not None: z=hi-1
        else: z=F(0)
        x[V[j]]=z
    return tuple(x[i] for i in range(n))


def multiply(I,J):
    a,b=I;c,d=J
    return a*c, None if b is None or d is None else b*d


def reciprocal(I):
    lo,hi=I
    return F(0) if hi is None else 1/hi, None if lo==0 else 1/lo


def contains(I,z):
    a,b=I
    return z==a if a==b else (a<z and (b is None or z<b))


def divide_product(I,J,target):
    K=reciprocal(J)
    K=(target*K[0],None if K[1] is None else target*K[1])
    a=max(I[0],K[0])
    b=min((r for r in (I[1],K[1]) if r is not None),default=None)
    z=a+1 if b is None else (a+b)/2
    if not contains(I,z) or not contains(K,z):
        raise AssertionError("interval product reverse substitution failed")
    return z


def interval_json(I):
    return [str(I[0]), None if I[1] is None else str(I[1])]


def blocks(adj,interior):
    """Tarjan edge blocks on the interior graph (iterative DFS)."""
    seen={};low={};stack=[];out=[]
    for root in sorted(interior):
        if root in seen: continue
        seen[root]=low[root]=len(seen)
        frames=[(root,-1,None,iter(adj[root]))]
        while frames:
            v,pe,p,items=frames[-1]
            entry=next(items,None)
            if entry is None:
                frames.pop()
                if p is not None:
                    low[p]=min(low[p],low[v])
                    if low[v]>=seen[p]:
                        C=[]
                        while True:
                            edge=stack.pop()
                            C.append(edge)
                            if edge==pe: break
                        out.append(C)
                continue
            u,e=entry
            if u not in interior or e==pe: continue
            if u not in seen:
                stack.append(e)
                seen[u]=low[u]=len(seen)
                frames.append((u,e,v,iter(adj[u])))
            elif seen[u]<seen[v]:
                low[v]=min(low[v],seen[u])
                stack.append(e)
    assert not stack
    return out


class Network:
    def __init__(self,spec):
        self.P=[tuple(map(F,p)) for p in spec["points"]]
        n=len(self.P)
        if not n or not len(self.P[0]) or any(len(x)!=len(self.P[0]) for x in self.P):
            raise ValueError("points must share a positive coordinate dimension")
        if any(isinstance(x,(float,bool)) for p in spec["points"] for x in p):
            raise ValueError("give exact integers or rational strings")
        self.I=set(range(n))-set(spec["boundary"])
        if any(not 0<=v<n for v in spec["boundary"]):
            raise ValueError("invalid boundary")
        self.E=[tuple(e) for e in spec["edges"]]
        self.A=[[] for _ in self.P]
        seen=set()
        for j,(u,v) in enumerate(self.E):
            if u==v or not 0<=u<n or not 0<=v<n or tuple(sorted((u,v))) in seen:
                raise ValueError("invalid or repeated edge")
            seen.add(tuple(sorted((u,v))))
            self.A[u].append((v,j));self.A[v].append((u,j))
        self.B=[]
        self.VB=[[] for _ in self.P]
        for es in blocks(self.A,self.I):
            A={}
            for e in es:
                u,v=self.E[e]
                A.setdefault(u,[]).append((v,e));A.setdefault(v,[]).append((u,e))
            if len(es)>1 and any(len(a)!=2 for a in A.values()):
                raise ValueError("interior graph is not a cactus")
            for v in A:
                self.VB[v].append(len(self.B))
            self.B.append(A)
        self.data={}
        self.W={}
        self.log=[]
        needed=4*len(self.P)+100
        if sys.getrecursionlimit()<needed:
            sys.setrecursionlimit(needed)

    def cycle(self,k,v):
        A=self.B[k]
        if len(A)==2:
            u,e=A[v][0]
            return [v,u],[e]
        vs=[v];es=[]
        u,e=min(A[v])
        es.append(e)
        while u!=v:
            vs.append(u)
            u,e=next((w,j) for w,j in A[u] if j!=es[-1])
            es.append(e)
        return vs,es

    def local(self,v,children=(),fixed=None,keep=None):
        N=self.A[v]
        m=len(N)
        pos={e:i for i,(_,e) in enumerate(N)}
        rows=[]
        def add(c,b=0,strict=False):
            a=[F(0)]*m
            for e,q in c.items():
                a[pos[e]]=F(q)
            rows.append((tuple(a),F(b),strict))
        def fix(e,z):
            add({e:1},z);add({e:-1},-z)
        for u,e in N:
            add({e:1},0,True)
        for j,p in enumerate(self.P[v]):
            a={e:self.P[u][j]-p for u,e in N}
            add(a);add({e:-x for e,x in a.items()})
        for ep,en,I in children:
            a,b=I
            if a==b:
                add({en:1,ep:-a})
                add({en:-1,ep:a})
            else:
                if a: add({en:1,ep:-a},0,True)
                if b is not None: add({en:-1,ep:b},0,True)
        if fixed:
            for e,z in fixed.items(): fix(e,z)
        r=fm(rows,m,None if keep is None else pos[keep])
        return r if keep is not None else {e:x for (_,e),x in zip(N,r)}

    def prepare(self,v,parent,pair=None):
        self.data[v]=None
        child_constraints=[]
        data=[]
        for k in self.VB[v]:
            if k==parent: continue
            vs,es=self.cycle(k,v)
            if len(es)==1:
                self.prepare(vs[1],k)
                data.append((vs,es,None))
            else:
                I=[self.prepare(u,k,(es[j-1],es[j])) for j,u in enumerate(vs[1:],1)]
                D=(F(1),F(1))
                for S in I:
                    D=multiply(D,S)
                msg=reciprocal(D)
                child_constraints.append((es[-1],es[0],msg))
                self.log.append({"root":v,"cycle":vs,"returned_ratio":interval_json(msg)})
                data.append((vs,es,I))
        self.data[v]=(child_constraints,data)
        try:
            if pair is None:
                self.local(v,child_constraints)
            else:
                return self.local(v,child_constraints,{pair[0]:F(1)},keep=pair[1])
        except Infeasible:
            raise Infeasible(v) from None

    def restore(self,v,fixed=None):
        constraints,data=self.data[v]
        W=self.local(v,constraints,fixed)
        for e,z in W.items():
            if e in self.W and self.W[e]!=z:
                raise AssertionError("asymmetric constructed edge")
            self.W[e]=z
        for vs,es,I in data:
            if I is None:
                self.restore(vs[1],{es[0]:W[es[0]]})
                continue
            suffix=[None]*(len(I)+1)
            suffix[-1]=(F(1),F(1))
            for j in reversed(range(len(I))):
                suffix[j]=multiply(I[j],suffix[j+1])
            target=W[es[-1]]/W[es[0]]
            prev=W[es[0]]
            for j,u in enumerate(vs[1:]):
                rho=divide_product(I[j],suffix[j+1],target)
                nxt=prev*rho;target/=rho
                self.restore(u,{es[j]:prev,es[j+1]:nxt})
                prev=nxt
            assert prev==W[es[-1]] and target==1

    def unicyclic_margin(self):
        """One interior cycle total; inf reciprocal-asymmetry factor to its length."""
        C=[j for j,A in enumerate(self.B) if len(A)>2]
        if len(C)!=1:
            raise ValueError("margin mode needs exactly one interior cycle")
        for v in sorted(self.I):
            try:
                self.local(v)
            except Infeasible:
                return {"locally_feasible":False,"empty_at":v}
        k=C[0]
        V,E=self.cycle(k,min(self.B[k]))
        I=[self.local(v,(),{E[j-1]:F(1)},keep=E[j]) for j,v in enumerate(V)]
        D=(F(1),F(1))
        for J in I:
            D=multiply(D,J)
        if contains(D,F(1)):
            z=F(1);attained=True
        elif D[0]>=1:
            z=D[0];attained=contains(D,z)
        else:
            assert D[1] is not None and 0<D[1]<=1
            z=1/D[1];attained=contains(D,D[1])
        return {"locally_feasible":True,"cycle":V,"ratio_intervals":[interval_json(J) for J in I],
                "product_interval":interval_json(D),"infimum_power":str(z),
                "power":len(V),"infimum_attained":attained}

    def run(self):
        try:
            for v in sorted(self.I):
                if v not in self.data:
                    self.prepare(v,None)
                    self.restore(v)
        except Infeasible as ex:
            return {"feasible":False,"empty_at":ex.args[0],"cycle_messages":self.log}
        W=[self.W.get(i,F(1)) for i in range(len(self.E))]
        for v in self.I:
            for k,p in enumerate(self.P[v]):
                assert sum((W[e]*(self.P[u][k]-p) for u,e in self.A[v]),F(0))==0
        return {"feasible":True,"weights":list(map(str,W)),"cycle_messages":self.log}


def analyze(spec):
    N=Network(spec)
    return N.unicyclic_margin() if spec.get("mode")=="unicyclic_margin" else N.run()


if __name__=="__main__":
    if sys.argv[1:]==["--example"]:
        print(json.dumps({"points":[[0,0],[1,0],[-1,0],[-2,0],[2,0]],
                          "edges":[[0,1],[0,2],[1,4],[2,3]],"boundary":[3,4]}))
    else:
        print(json.dumps(analyze(json.load(sys.stdin)),indent=2))
